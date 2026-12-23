#!/usr/bin/env python3
"""Original against fast code on flows that are not among the four reference cases, as averages over many replicas.

  new_flows.py original [--workers W] [FLOW ...]         runs the ORIGINAL code (hours; stops and resumes) and stores its
                                                         replicas in new_flows/<flow>.npz
  new_flows.py test [--code CMD] [--seed S] [FLOW ...]   runs the code under test and compares (default: all but open_question,
                                                         which takes long)

THE TEST. Null hypothesis: the replicas of both codes come from the same distribution. Then it does not matter which
code a replica came from, so the labels are shuffled many times and the real split must not stand out. This needs no
calibration and assumes nothing about correlations between cells or the shape of the noise. Four statistics:
  worst row     largest difference in error bars over all rows and quantities
  all rows      root mean square of the same
  smooth        the same for projections on polynomials in height (and time): small shifts spread over many cells
  noise         ratio of the scatter of the replicas, worst quantity
Lost replicas: with strong flows the weights of a replica can run away. The original then dies with "w is NaN", the fast code
stops. Such replicas are counted in both codes and the averages are over the others. If any was lost there is a fifth statistic:
  lost          Fisher's exact test of the two counts
Any other failure of either code ends the test with an error.
A flow is DIFFERENT if the smallest p-value, times their number, is below 0.01 (chance of a false alarm: 1 in 100 per flow).
The "amplitude" lines say how big a difference could have been missed: the departure from equilibrium of the code under
test relative to the original's, fitted over the whole profile, with one standard error.
Exit code 0: no flow different; 1: at least one; 4: error."""
import argparse, csv, json, math, shlex, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from compare import QUANT
import calibrate_suite as cs
import run_java_check as rj
import suite_stats as ss

ROOT = Path(__file__).resolve().parents[2]
STORE, RUNS = ROOT / "new_flows", ROOT / "runs/new_flows"
ALPHA = 0.01
P0 = {"wall_temperature_top_K": 300.0, "wall_temperature_bottom_K": 300.0, "reference_temperature_K": 300.0, "wall_speed_over_most_probable_speed": 0.0,
      "reference_number_density_per_m3": 1.4e17, "molecular_mass_kg": 5e-26, "molecular_diameter_m": 4e-10, "neighbours_per_kernel": 10,
      "total_steps": 1000, "transient_snapshots": 1, "steady_sampling_starts_at_step": 0}


def flow(text, kind, kn, cells, pk, dt, replicas, samples, **more):
    names = {"wall": "wall_speed_over_most_probable_speed", "nb": "neighbours_per_kernel", "start": "steady_sampling_starts_at_step",
             "snapshots": "transient_snapshots", "steps": "total_steps"}
    p = dict(P0, knudsen=kn, cells=cells, particles_per_cell=pk, time_step_over_mean_collision_time=dt)
    dT = more.pop("dT", 0.0)
    p["wall_temperature_top_K"] += dT; p["wall_temperature_bottom_K"] -= dT
    p.update({names[k]: v for k, v in more.items()})
    return {"description": text, "kind": kind, "parameters": p, "replicas": replicas, "samples": samples}


# samples: steps after the sampling start (steady), ensembles (transient), per replica
FLOWS = {
    "mixed": flow("moving AND heated walls, Kn 0.3", "steady", 0.3, 20, 400, 0.2, 160, 9599, wall=0.05, dT=8.0, start=400),
    "heat": flow("heat conduction only, Kn 3", "steady", 3.0, 12, 400, 0.03, 160, 18999, dT=15.0, start=1000),
    "startup": flow("walls start to move at time 0, Kn 1, resolved in time", "transient", 1.0, 16, 1000, 0.1, 200, 40, wall=0.1, snapshots=25, steps=26),
    "tiny_signal": flow("Couette flow with walls at 0.8 m/s, Kn 1", "steady", 1.0, 24, 200, 0.0417, 160, 18999, wall=0.002, start=1000),
    "many_neighbours": flow("walls at 280 and 320 K, Kn 0.1, 30 neighbours", "steady", 0.1, 10, 1000, 0.5, 160, 2699, dT=20.0, nb=30, start=300),
    # The one open question of the development (LOG.md 23): temperature 0.45 +- 0.15% lower than the original at 1,600 particles per cell.
    "open_question": flow("reference case Kn 1 with 1,600 particles per cell", "steady", 1.0, 24, 1600, 1 / 24, 288, 19199,
                          wall=0.08475763099999999, start=800),
    # added later; at the end, because the seeds go by position
    "strong": flow("fast walls at 270 and 330 K, Kn 0.5: far from equilibrium for this method", "steady", 0.5, 16, 1000, 0.1, 160, 4799,
                   wall=0.3, dT=30.0, nb=20, start=400),
    "free": flow("nearly free flight, Kn 20, moving and heated walls", "steady", 20.0, 8, 400, 0.01, 160, 19999, wall=0.1, dT=10.0, start=4000),
    "heat_startup": flow("walls jump to 280 and 320 K at time 0, Kn 0.3, resolved in time", "transient", 0.3, 20, 800, 0.1, 200, 40, dT=20.0,
                         snapshots=25, steps=26),
    "runaway": flow("as strong, but too few particles and neighbours: weights run away in some replicas", "steady", 0.5, 16, 400, 0.1, 480, 4799,
                    wall=0.3, dT=30.0, start=400),
}
SEED = {name: 7_000_000 + 10_000 * i for i, name in enumerate(FLOWS)}


def case_file(name):
    f = FLOWS[name]
    c = {"name": name, "tier": 0, "kind": f["kind"], "description": f["description"], "parameters": f["parameters"]}
    RUNS.mkdir(parents=True, exist_ok=True)
    (RUNS / f"{name}.json").write_text(json.dumps(c, indent=1) + "\n")
    return c


def run_original(job):
    """rj.run, but a replica that died of "w is NaN" is a result, not a failure"""
    name, rep = job[0], job[1]
    mark = rj.OUT / name / f"{rep:04d}.lost"
    if mark.exists():
        return f"skip {name} {rep}"
    msg = rj.run(job)
    err = rj.OUT / "work" / f"{name}_{rep:04d}" / "stderr.txt"
    if msg.startswith(("FAIL", "LOST")) and "w is NaN" in err.read_text(errors="replace"):
        mark.parent.mkdir(parents=True, exist_ok=True)
        mark.touch()
        return f"LOST {name} {rep}, w is NaN"
    return msg


def original(names, workers):
    rj.OUT = RUNS / "original"
    rj.OUT.mkdir(parents=True, exist_ok=True)
    cls = rj.build()
    for name in names:
        f, c = FLOWS[name], case_file(name)
        steady = f["kind"] == "steady"
        steps = f["parameters"]["steady_sampling_starts_at_step"] + 1 + f["samples"] if steady else None
        jobs = [(name, r, steps, 1 if steady else f["samples"], SEED[name] + r, f["parameters"], cls) for r in range(f["replicas"])]
        t0 = time.time()
        with ThreadPoolExecutor(workers) as ex:
            for n, msg in enumerate(ex.map(run_original, jobs), 1):
                if msg.startswith(("FAIL", "LOST")) or n % 16 == 0 or n == len(jobs):
                    print(f"{time.strftime('%H:%M:%S')} [{n}/{len(jobs)}] {msg}", flush=True)
        V, S = cs.load_replicas(rj.OUT / name, c)
        lost = len(list((rj.OUT / name).glob("*.lost")))
        assert len(V) + lost == f["replicas"], f"{name}: only {len(V)} of {f['replicas']} replicas finished, {lost} lost"
        STORE.mkdir(exist_ok=True)
        np.savez_compressed(STORE / f"{name}.npz", replicas=V.astype(np.float32 if len(V[0]) > 100 else np.float64), samples=S, lost=lost, first_seed=SEED[name],
                            parameters=json.dumps(f["parameters"], sort_keys=True))
        print(f"{name}: {len(V)} replicas x {S} samples stored, {lost} lost, {time.time() - t0:.0f} s", flush=True)


def statistics(X, L, M):
    """X: (replicas, columns); L: (splits, replicas) of 0/1, 1 = code under test; M: columns -> group (0 rows, 1 modes), and quantity"""
    group, quantity = M
    n1 = L.sum(1, keepdims=True); n0 = L.shape[1] - n1
    X2 = X * X
    m1, m0 = L @ X / n1, (1 - L) @ X / n0
    v1, v0 = (L @ X2 / n1 - m1**2) * n1 / (n1 - 1), ((1 - L) @ X2 / n0 - m0**2) * n0 / (n0 - 1)
    t = (m1 - m0) / np.sqrt(v1 / n1 + v0 / n0)
    rows, modes = t[:, group == 0], t[:, group == 1]
    noise = np.stack([np.log(v1[:, (group == 0) & (quantity == q)].sum(1) / v0[:, (group == 0) & (quantity == q)].sum(1)) / 2 for q in range(5)], 1)
    return {"worst row": np.abs(rows).max(1), "all rows": np.sqrt((rows**2).mean(1)), "smooth": np.sqrt((modes**2).mean(1)), "noise": np.abs(noise).max(1)}, noise


def compare(old, new, cells, splits, seed=12345):
    """old, new: departures from equilibrium (replicas, rows, 5). Returns the p-values, the statistics, the noise ratios.
    Everything that is not a label (scales, rows left out) comes from all replicas together, or shuffling would not be fair."""
    both = np.concatenate([old, new])
    sd = both.std(0, ddof=1)
    use = sd >= ss.QUIET * np.median(sd, 0)
    both = both / np.where(sd > 0, sd, 1)
    modes = ss.mode_matrix(cells, old.shape[1] // cells)
    cols, group, quantity = [], [], []
    for q in range(5):
        x = both[:, use[:, q], q]
        y = both[:, :, q] @ (modes * use[:, q, None])
        if q == 0: y = np.delete(y, np.arange(0, y.shape[1], 4), 1)           # uniform density = total mass, tested exactly in test()
        cols += [x, y]; group += [0] * x.shape[1] + [1] * y.shape[1]; quantity += [q] * (x.shape[1] + y.shape[1])
    X, M = np.concatenate(cols, 1), (np.array(group), np.array(quantity))
    X = X - X.mean(0)
    rng, real = np.random.default_rng(seed), np.r_[np.zeros(len(old)), np.ones(len(new))][None]
    s0, noise = statistics(X, real, M)
    count, done = {k: 0 for k in s0}, 0
    while done < splits:
        s, _ = statistics(X, np.stack([rng.permutation(real[0]) for _ in range(100)]), M)
        for k in s: count[k] += int((s[k] >= s0[k] - 1e-12).sum())
        done += 100
    return {k: (count[k] + 1) / (done + 1) for k in s0}, s0, noise[0], sd, int((M[0] == 0).sum())


def fisher(a, m, b, n):
    """two-sided p-value for a of m against b of n"""
    log = lambda N, k: math.lgamma(N + 1) - math.lgamma(k + 1) - math.lgamma(N - k + 1)
    p = [math.exp(log(m, k) + log(n, a + b - k) - log(m + n, a + b)) for k in range(max(0, a + b - n), min(m, a + b) + 1)]
    p0 = p[a - max(0, a + b - n)]
    return min(1.0, sum(x for x in p if x <= p0 * (1 + 1e-9)))


def test(names, code, seed, factor, workers, splits):
    different = 0
    out = RUNS / "test"; out.mkdir(parents=True, exist_ok=True)
    summary = []
    for name in names:
        f, c = FLOWS[name], case_file(name)
        if not (STORE / f"{name}.npz").exists():
            print(f"{name}: no stored replicas of the original code; run: new_flows.py original {name}", file=sys.stderr); sys.exit(4)
        z = np.load(STORE / f"{name}.npz")
        if str(z["parameters"]) != json.dumps(f["parameters"], sort_keys=True) or int(z["samples"]) != f["samples"]:
            print(f"{name}: the stored replicas were made with other settings", file=sys.stderr); sys.exit(4)
        old = z["replicas"].astype(float)
        lost_old = int(z["lost"]) if "lost" in z else 0
        asked_old = len(old) + lost_old
        asked = factor * asked_old
        t0 = time.time()
        each = out / f"{name}.each.csv"
        r = subprocess.run(shlex.split(code) + [str(RUNS / f"{name}.json"), str(out / f"{name}.csv"), "--seed", str(seed + SEED[name]), "--replicas", str(asked),
                           "--samples", str(f["samples"]), "--workers", str(workers), "--each", str(each), "--skip-diverged"], cwd=ROOT, capture_output=True, text=True)
        if r.returncode:
            print(f"{name}: the code under test failed\n{r.stderr[-1500:]}", file=sys.stderr); sys.exit(4)
        new = np.loadtxt(each, delimiter=",", skiprows=1)
        n = len(np.unique(new[:, 0])); lost = asked - n
        new = new[:, 2:].reshape(n, -1, 5)
        each.unlink()
        p = f["parameters"]
        eq = np.array([p["reference_number_density_per_m3"], 0, 0, p["reference_temperature_K"], 0])
        old, new = old - eq, new - eq
        snaps = old.shape[1] // p["cells"]
        pv, s0, noise, sd, rows = compare(old, new, p["cells"], splits)
        mass = float(np.abs(new[:, :, 0].reshape(n, snaps, -1).mean(2) / eq[0]).max())
        if lost or lost_old:
            pv["lost"] = fisher(lost_old, asked_old, lost, asked)
        bad = len(pv) * min(pv.values()) < ALPHA or mass > ss.MASS_TOL
        different += bad
        print(f"{name}: {f['description']}. {'DIFFERENT' if bad else 'no difference'}\n    {len(old)} original and {n} new replicas x {f['samples']} samples; new code {time.time() - t0:.0f} s; mass error {mass:.0e}")
        if "lost" in pv:
            print(f"    lost, weights ran away: original {lost_old} of {asked_old}, new {lost} of {asked}")
        print("    p-values: " + ", ".join(f"{k} {v:.3f}" for k, v in pv.items()) + f"   (worst row {s0['worst row'][0]:.1f} error bars of {rows} rows)")
        F, N = old.mean(0), new.mean(0)
        amp = []
        for q in range(5):
            # amplitude relative to the original, noise of both codes from the replicas; only where the signal is seen well
            u = F[:, q] / (F[:, q] @ F[:, q])
            a, b = old[:, :, q] @ u, new[:, :, q] @ u
            e = math.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))
            signal = math.sqrt((F[:, q]**2).mean() / (sd[:, q]**2).mean() * len(old))
            if signal > 10:
                amp.append(f"{QUANT[q]} {100 * (b.mean() - a.mean()):+.2f} +- {100 * e:.2f}%")
        print("    amplitude: " + ", ".join(amp) + "\n    noise per replica, new/original: " + ", ".join(f"{math.exp(noise[q]):.2f}" for q in range(5)), flush=True)
        summary.append({"flow": name, "different": bool(bad), "p_values": pv, "amplitude": amp, "mass_error": mass, "original_replicas": len(old), "new_replicas": n,
                        "original_lost": lost_old, "new_lost": lost})
    (out / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(f"\n{len(names)} flows, {different} different")
    sys.exit(1 if different else 0)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("what", choices=["original", "test"]); ap.add_argument("flows", nargs="*", metavar="FLOW", help=", ".join(FLOWS))
    ap.add_argument("--code", default=str(ROOT / "fastjava/run-case")); ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--seed", type=int, default=800_000_000); ap.add_argument("--factor", type=int, default=2, help="new replicas per original one")
    ap.add_argument("--splits", type=int, default=10000)
    a = ap.parse_args()
    unknown = [x for x in a.flows if x not in FLOWS]
    if unknown:
        ap.error("unknown flow " + ", ".join(unknown))
    if a.what == "original":
        original(a.flows or list(FLOWS), a.workers)
    else:
        test(a.flows or [x for x in FLOWS if x != "open_question"], a.code, a.seed, a.factor, a.workers, a.splits)
