#!/usr/bin/env python3
"""One-time careful check: run the final Java code on every reference case.

Runs many independent replicas (different seeds) of each case in
references/, in parallel, and stores each replica's profiles as text under
runs/java_check/<case>/<replica>.txt.gz. Finished replicas are skipped, so the
script can be stopped and restarted.

Usage:  python3 tools/validation/run_java_check.py [--workers 8] [--test]
The original source in edu/ is not modified: a copy is compiled
with the same velocity integer-division fix the reference converter applies."""
import argparse, gzip, hashlib, json, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "runs/java_check"
SRC = ROOT                                  # holds edu/, the original code
BUG, FIX = "(Eq.Nsamples/Eq.Nsteps)", "((double)Eq.Nsamples/Eq.Nsteps)"

# case -> (replicas, total steps per replica, ensembles per replica)
PLAN = {
    "tier3_kn0.1_transient_temperature_step": (150, None, 10),
    "tier2_kn0.1_couette_heating": (16, 20000, 1),
    "tier2_kn1_couette": (16, 300000, 1),
    "tier1_kn10_couette_heating": (16, 100000, 1),
}
TEST = {"tier3_kn0.1_transient_temperature_step": (2, None, 1), "tier2_kn0.1_couette_heating": (2, 1200, 1),
        "tier2_kn1_couette": (2, 5000, 1), "tier1_kn10_couette_heating": (2, 41000, 1)}  # about 11 minutes


def build():
    cls, src = OUT / "classes", OUT / "src"
    # built before from the same source? then use that
    source = hashlib.sha256(b"".join(f.read_bytes() for f in sorted((SRC / "edu").rglob("*.java")))).hexdigest()
    stamp = OUT / "classes.source"
    if (cls / "ExtractResult.class").exists() and stamp.exists() and stamp.read_text() == source:
        return cls
    shutil.rmtree(src, ignore_errors=True)
    shutil.rmtree(cls, ignore_errors=True)
    shutil.copytree(SRC / "edu", src / "edu")
    cell = next(src.rglob("Cell.java"))
    text = cell.read_text(errors="replace")
    assert BUG in text
    cell.write_text(text.replace(BUG, FIX))
    files = [str(f) for f in src.rglob("*.java")] + [str(ROOT / "tools/validation/ExtractResult.java")]
    subprocess.run(["javac", "-nowarn", "-encoding", "ISO-8859-1", "-d", str(cls)] + files, check=True)
    stamp.write_text(source)
    return cls


def input_txt(p, steps, ensembles, seed):
    steady = steps is not None
    # the original knows only T0 + dT above and T0 - dT below
    if abs(p["wall_temperature_top_K"] + p["wall_temperature_bottom_K"] - 2 * p["reference_temperature_K"]) > 1e-9:
        raise ValueError("the original code needs wall temperatures symmetric about the reference temperature")
    kv = {
        "totalSteps": steps if steady else p["total_steps"],
        "pkPerCell": p["particles_per_cell"],
        "startSSSampling": p["steady_sampling_starts_at_step"] if steady else -1,
        "relativeDt": repr(p["time_step_over_mean_collision_time"]),
        "PKS_EPS": p["neighbours_per_kernel"],
        "dT": repr(p["wall_temperature_top_K"] - p["reference_temperature_K"]),
        "NormalizedWallSpeed": repr(p["wall_speed_over_most_probable_speed"]),
        "celly": p["cells"],
        "NormalizedLy": repr(1.0 / p["knudsen"]),
        "dia": repr(p["molecular_diameter_m"]), "n0Ref": repr(p["reference_number_density_per_m3"]),
        "mass": repr(p["molecular_mass_kg"]), "TRef": repr(p["reference_temperature_K"]),
        "totalEnsembles": ensembles,
        "endTransSampling": 1 if steady else p["transient_snapshots"],
        "regularDSMC": "false", "homolleIC": "false", "deleteRestart": "true", "refState": 1,
        "cellx": 1, "cellz": 1, "NormalizedLx": 1, "NormalizedLz": 1,
        "randomSeed": seed, "defPkVCell": 10,
    }
    return "".join(f"{k}={v}\n" for k, v in kv.items())


def run(job):
    case, rep, steps, ens, seed, params, cls = job
    final = OUT / case / f"{rep:04d}.txt.gz"
    if final.exists():
        return f"skip {case} {rep}"
    work = OUT / "work" / f"{case}_{rep:04d}"
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    (work / "input.txt").write_text(input_txt(params, steps, ens, seed))
    t0 = time.time()
    java = ["nice", "-n", "10", "java", "-Xmx600m", "-XX:+UseSerialGC", "-cp", str(cls)]
    with open(work / "stderr.txt", "w") as err:
        r = subprocess.run(java + ["edu.mit.husain.DSMCVR3D.DSMCVR3D"], cwd=work, stdout=subprocess.DEVNULL, stderr=err)
    res = list(work.glob("*.result"))
    if r.returncode != 0 or not res:
        return f"FAIL {case} {rep} rc={r.returncode} (see {work}/stderr.txt)"
    text = subprocess.run(java + ["ExtractResult", str(res[0])], check=True, capture_output=True, text=True).stdout
    final.parent.mkdir(parents=True, exist_ok=True)
    tmp = final.with_suffix(".tmp")
    with gzip.open(tmp, "wt") as fh:
        fh.write(f"# seed {seed} ensembles {ens} steps {steps}\n" + text)
    tmp.rename(final)
    shutil.rmtree(work, ignore_errors=True)
    return f"done {case} {rep} {time.time() - t0:.0f}s"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--test", action="store_true")
    ap.add_argument("--replicas", action="append", default=[], metavar="CASE=N",
                    help="raise the replica count of one case; finished replicas are kept")
    a = ap.parse_args()
    global OUT
    if a.test:
        OUT = ROOT / "runs/java_check_test"
    OUT.mkdir(parents=True, exist_ok=True)
    cls = build()
    per_case = []
    more = {c: int(n) for c, n in (s.split("=") for s in a.replicas)}
    for ci, (case, (reps, steps, ens)) in enumerate((TEST if a.test else PLAN).items()):
        reps = more.get(case, reps)
        params = json.load(open(ROOT / "references" / case / "case.json"))["parameters"]
        per_case.append([(case, r, steps, ens, 100000 * (ci + 1) + r, params, cls) for r in range(reps)])
    jobs, i = [], 0          # interleave cases so a partial night still covers all of them
    while any(per_case):
        for lst in per_case:
            take = max(1, len(lst) // 16) if lst else 0
            jobs += lst[:take]; del lst[:take]
    log = open(OUT / "progress.log", "a")
    n = 0
    with ThreadPoolExecutor(a.workers) as ex:
        for msg in ex.map(run, jobs):
            n += 1
            line = f"{time.strftime('%Y-%m-%d %H:%M:%S')} [{n}/{len(jobs)}] {msg}"
            print(line, flush=True); log.write(line + "\n"); log.flush()


if __name__ == "__main__":
    main()
