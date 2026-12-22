#!/usr/bin/env python3
"""Measure what the suite can and cannot tell, from replicas already on disk, and write the
critical values that run_suite.py uses (tools/validation/suite_calibration.json).

  calibrate_suite.py critical     random splits of the final-code replicas -> critical values
  calibrate_suite.py samples      how many replicas a conclusive verdict needs
  calibrate_suite.py false-alarm  how often the spec verdict and the same-code test reject a correct code
  calibrate_suite.py detect       how often they catch codes known to differ
  calibrate_suite.py sensitivity  the smallest amplitude error they catch
Needs runs/ (not in the repository). Run "critical" again only if references/ is rebuilt.

HOW THE NUMBERS ARE OBTAINED
Splits: the final-code replicas are split at random into a pseudo-new set of R and a
pseudo-reference of the other n - R. The two never share a replica. The pseudo-reference is
smaller than the real one, so a split of R against n - R has the noise of a smaller run
against the full reference: 1/m = 1/R + 1/(n-R) - 1/n. m is at most n/3.
Resampling: to reach any run size, both sets are drawn with replacement from the centred
replicas (R for the new one, n for the reference). Checked against the splits in "false-alarm".
A known-different set is always independent of the reference (other seeds).
"""
import argparse, gzip, hashlib, json, sys, time
import numpy as np
from compare import judge, overall_verdict, QUANT
import suite_stats as ss

RUNS = ss.ROOT / "runs"
GRID = {"tier1_kn10_couette_heating": [8, 16, 32, 48], "tier2_kn1_couette": [8, 16, 24, 48, 72],
        "tier2_kn0.1_couette_heating": [8, 16, 32, 48], "tier3_kn0.1_transient_temperature_step": [8, 16, 32, 100, 300]}
K1, K01, T3, T1 = "tier2_kn1_couette", "tier2_kn0.1_couette_heating", "tier3_kn0.1_transient_temperature_step", "tier1_kn10_couette_heating"
KNOWN = [  # label, case, folder, does it differ from the final code?
    ("archived code", K1, "archived_code_check/" + K1, True), ("archived code", K01, "archived_code_check/" + K01, True),
    ("archived code", T3, "archived_code_check/" + T3, True),
    ("kn1_norenorm", K1, "variants/kn1_norenorm", True), ("kn1_projection", K1, "variants/kn1_projection", True),
    ("kn1_n100_s2", K1, "variants/kn1_n100_s2", True), ("kn1_n100_s5", K1, "variants/kn1_n100_s5", True),
    ("kn1_n100_s20", K1, "variants/kn1_n100_s20", True),
    ("tier1_projection", T1, "variants/tier1_projection", True), ("kn01_projection", K01, "variants/kn01_projection", True),
    ("tier3_projection", T3, "variants/tier3_projection", True),
    ("final code, other grid setting", K01, "final_code_defpk6", False)]


QUICK = {T1: 4000, K1: 30000, K01: 2400, T3: 10}     # samples per replica of "quick" in run_suite.py, 16 replicas


def load_replicas(folder, case, pick=None):
    """(replicas, rows, 5) and samples per replica. pick: positions in the sorted file list."""
    keys = {k: i for i, k in enumerate(ss.expected_keys(case))}
    out, samples = [], set()
    files = sorted(folder.glob("*.txt.gz"))
    for f in files if pick is None else [files[i] for i in pick]:
        a = np.full((len(keys), 5), np.nan)
        with gzip.open(f, "rt") as fh:
            for line in fh:
                if line[0] not in "ST":
                    continue
                p = line.split()
                k = ("steady" if p[0] == "SS" else p[0][1:], int(p[1]))
                if k in keys:
                    a[keys[k]] = [float(x) for x in p[2:7]]; samples.add(float(p[-1]))
        assert np.isfinite(a).all(), f
        out.append(a)
    assert len(samples) == 1, (folder, samples)
    return np.array(out), int(samples.pop())


class Case:
    def __init__(self, name):
        d = ss.ROOT / "references" / name
        self.name, self.case = name, json.loads((d / "case.json").read_text())
        self.sha = hashlib.sha256((d / "final_code.csv").read_bytes()).hexdigest()
        self.V, self.S = load_replicas(RUNS / "java_check" / name, self.case)
        self.n = len(self.V)
        p = self.case["parameters"]
        self.cells, self.snaps = p["cells"], len(self.V[0]) // p["cells"]
        self.eq = np.array([p["reference_number_density_per_m3"], 0, 0, p["reference_temperature_K"], 0])
        self.mean, self.sd = self.V.mean(0), self.V.std(0, ddof=1)
        f, fe = ss.read_strict(d / "final_code.csv", self.case)
        assert np.allclose(f, self.mean, rtol=1e-9, atol=1e-9 * np.abs(self.mean).max()), "replicas are not the ones behind final_code.csv"
        self.judged = 300 * fe.max(0) <= np.abs(f - self.eq).max(0)

    def reference(self, V):
        r = ss.Reference(V.mean(0), V.std(0, ddof=1), len(V), self.cells, self.snaps)
        r.set_cov(V - self.mean)
        return r

    def full_reference(self):
        return self.reference(self.V)

    def spec(self, X, ref_mean, ref_se):
        """Spec verdict of the replicas X, signal and judged quantities as with the real reference."""
        N, NE = X.mean(0), X.std(0, ddof=1) / len(X)**0.5
        J = judge(N, NE, ref_mean, ref_se, self.mean, self.sd / self.n**0.5, self.eq)
        return overall_verdict([j["verdict"] for j in J]), any(j["verdict"] and j["rows_breaking_fail_rule"] for j in J)


class Columns:
    """The same (replicas, rows, 5) array stored per quantity: fast to project."""
    def __init__(self, D):
        self.a = [np.ascontiguousarray(D[..., q]) for q in range(5)]

    def __getitem__(self, key):
        return self.a[key[-1]]


def halves(X):
    h = len(X) // 2
    return [(x.mean(0), x.std(0, ddof=1) / h**0.5) for x in (X[:h], X[h:2 * h])]


def cmd_critical(C, rng, splits):
    crit = {t: {} for t in ss.TESTS}
    DT = Columns(C.V - C.mean)
    for R in GRID[C.name]:
        t0, N = time.time(), splits // (10 if C.snaps > 1 else 1)
        D = C.V - C.mean                      # pseudo-reference moments = total minus the pseudo-new set
        S1, S2, n = D.sum(0), (D**2).sum(0), C.n - R
        vals = {t: [] for t in ss.TESTS}
        for _ in range(N):
            p = rng.permutation(C.n)
            X = D[p[:R]]
            m = (S1 - X.sum(0)) / n
            ref = ss.Reference(m, np.sqrt(np.maximum((S2 - (X**2).sum(0) - n * m**2) / (n - 1), 0)), n, C.cells, C.snaps)
            P = ref.project(DT)
            ref.icov = np.linalg.inv(np.cov(P[p[R:]].T))
            s = ss.same_code_stats(ref, halves(X), R)
            for t in ss.TESTS:
                vals[t].append(s[t])
        for t in ss.TESTS:
            # tests of the mean: only small R, where the pseudo-reference is nearly as good as the real one
            if t in ("max_z", "rms_z", "modes", "modes_low") and R > C.n // 6:
                continue
            crit[t][R] = float(np.quantile(vals[t], 1 - ss.ALPHA_CASE / len(ss.TESTS)))
        any_ = np.mean([any(vals[t][i] > crit[t][R] for t in ss.TESTS if R in crit[t]) for i in range(N)])
        print(f"  {C.name} R={R:3d} ({N} splits, {time.time()-t0:.0f}s) " +
              " ".join(f"{t} {np.median(vals[t]):.2f}/{crit[t].get(R, float('nan')):.2f}" for t in ss.TESTS) + f"  any {100*any_:.2f}%", flush=True)
    ref = C.full_reference()
    return {"reference_sha256": C.sha, "replicas": C.n, "samples_per_replica": C.S, "critical": crit,
            "splits": N, "modes": int(ref.keep.sum()), "mode_cov": np.linalg.inv(ref.icov).tolist()}


def cmd_samples(C, rng, draws):
    X = (C.V - C.mean) * (C.n / (C.n - 1))**0.5
    sig = np.abs(C.mean - C.eq).max(0)
    print(f"{C.name}: {C.S} samples per reference replica, reference has {C.n}")
    for j, q in enumerate(QUANT):
        rel = 300 * C.sd[:, j].max() / sig[j]          # 3 error bars of one replica, % of signal, worst row
        ref = rel / C.n**0.5
        if C.judged[j]:
            R = rel**2 / (1 - ref**2)
            print(f"   {q:12s} 3 error bars: one replica {rel:5.2f}%, reference {ref:4.2f}%  -> at least {R:6.1f} replicas = {R*C.S:.3g} samples")
        else:
            print(f"   {q:12s} not judged at 1% (reference itself has {ref:.2f}%)")
    print("     R   samples   inconclusive   spec FAIL (same code)")
    base = 100 if C.snaps > 1 else 8
    for R in [r for m in (1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 9, 10, 12) for r in [int(base * m)]]:
        n = draws // (10 if C.snaps > 1 else 1)
        c = [boot(C, X, R, rng)[0] for _ in range(n)]
        print(f"   {R:4d} {R*C.S:9.3g} {100*np.mean([v == 'INCONCLUSIVE' for v in c]):10.1f}% {100*np.mean([v == 'FAIL' for v in c]):10.2f}%   ({n} draws)", flush=True)


def boot(C, X, R, rng):
    Y = X[rng.integers(0, C.n, C.n)]
    return C.spec(C.mean + X[rng.integers(0, C.n, R)], C.mean + Y.mean(0), Y.std(0, ddof=1) / C.n**0.5)


def cmd_false_alarm(C, rng, draws):
    X = (C.V - C.mean) * (C.n / (C.n - 1))**0.5
    n = draws // (10 if C.snaps > 1 else 1)
    print(f"{C.name}  ({n} splits; reference {C.n} replicas)")
    print("    R   ref  like a run of   spec: PASS  INCONCL.   FAIL   rows break fail rule     resampled at that size: FAIL   rows break")
    for R in GRID[C.name]:
        res, raw = [], []
        for _ in range(n):
            p = rng.permutation(C.n)
            Y = C.V[p[R:]]
            v, b = C.spec(C.V[p[:R]], Y.mean(0), Y.std(0, ddof=1) / len(Y)**0.5)
            res.append(v); raw.append(b)
        m = 1 / (1 / R + 1 / (C.n - R) - 1 / C.n)
        bt = [boot(C, X, round(m), rng) for _ in range(n)]
        f = lambda s: 100 * np.mean([r == s for r in res])
        print(f"  {R:3d}  {C.n-R:4d}  {m:8.0f}      {f('PASS'):8.1f}% {f('INCONCLUSIVE'):7.1f}% {f('FAIL'):6.2f}% {100*np.mean(raw):12.2f}%"
              f"   {'':22s}{100*np.mean([v == 'FAIL' for v, _ in bt]):6.2f}% {100*np.mean([b for _, b in bt]):9.2f}%", flush=True)


def cmd_same_code_false_alarm(C, rng, draws, cal):
    """The same-code test at the sizes run_suite.py uses. Both sets resampled from the centred final-code replicas."""
    from run_suite import LEVELS
    X = (C.V - C.mean) * (C.n / (C.n - 1))**0.5
    DT, n = Columns(X), max(200, draws // (100 if C.snaps > 1 else 10))
    for level in LEVELS:
        R, N = LEVELS[level][C.name]
        rel, hits = N / C.S, []
        for _ in range(n):
            i = rng.integers(0, C.n, C.n)
            Y = X[i]
            ref = ss.Reference(Y.mean(0), Y.std(0, ddof=1), C.n, C.cells, C.snaps)
            ref.icov = np.linalg.inv(np.cov(ref.project(DT)[i].T))
            hits.append(flags(cal, ref, X[rng.integers(0, C.n, R)] / rel**0.5, rel))
        print(f"  {level:5s} {R} x {N}: same-code test rejects the same code in {100*np.mean([bool(h) for h in hits]):.2f}% of {n} draws"
              f"  (" + " ".join(f"{t} {100*np.mean([t in h for h in hits]):.2f}" for t in ss.TESTS) + ")", flush=True)


def cmd_sensitivity(C, rng, cal):
    """Smallest amplitude error of one quantity (its whole departure from equilibrium scaled by 1 + e) that is seen in
    at least 9 of 10 runs, on made-up runs of the sizes run_suite.py uses. The reference error is included."""
    from run_suite import LEVELS
    X = (C.V - C.mean) * (C.n / (C.n - 1))**0.5
    ref, n = C.full_reference(), 40 if C.snaps > 1 else 300
    se = C.sd / C.n**0.5
    for level in LEVELS:
        R, N = LEVELS[level][C.name]
        rel = N / C.S
        runs = [C.mean + X[rng.integers(0, C.n, C.n)].mean(0) + X[rng.integers(0, C.n, R)] / rel**0.5 for _ in range(n)]
        for j in np.where(C.judged)[0]:
            found = {}
            for e in (0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3, 5, 7, 10, 15, 20):
                shift = np.zeros_like(C.mean)
                shift[:, j] = e / 100 * (C.mean - C.eq)[:, j]
                if "same code" not in found and np.mean([bool(flags(cal, ref, Y + shift, rel)) for Y in runs]) >= 0.9:
                    found["same code"] = e
                if "spec FAIL" not in found and np.mean([C.spec(Y + shift, C.mean, se)[0] == "FAIL" for Y in runs]) >= 0.9:
                    found["spec FAIL"] = e
                if len(found) == 2:
                    break
            print(f"  {C.name} {level:5s} {QUANT[j]:12s} amplitude error seen in 90% of runs: same-code test {found.get('same code', '>20')}%, spec FAIL {found.get('spec FAIL', '>20')}%", flush=True)


def flags(cal, ref, X, rel):
    """Which same-code tests reject the replicas X. rel: samples per replica / those of a reference replica."""
    s = ss.same_code_stats(ref, halves(X), len(X) * rel)
    c = ss.critical(cal, len(X))
    return [t for t in ss.TESTS if s[t] > c[t]]


def cmd_detect(cases, rng, cal, draws=300):
    print("Share of draws rejected. 'spec' = verdict of the spec, 'same code' = separate statistic, 'mass' = exact check.")
    print("Shift = difference of the full-set means, worst cell, % of signal (its own noise included).")
    for label, name, folder, differs in KNOWN:
        if name not in cases:
            continue
        C = cases[name]
        d = RUNS / folder / name
        X, S = load_replicas(d if d.exists() else RUNS / folder, C.case)
        rel, ref = S / C.S, C.full_reference()
        shift = 100 * np.abs(X.mean(0) - C.mean).max(0) / np.abs(C.mean - C.eq).max(0)
        print(f"{label}  [{name}]  {len(X)} replicas x {S} samples  worst shift: " +
              ", ".join(f"{q} {shift[j]:.2f}%" for j, q in enumerate(QUANT) if C.judged[j]) +
              f"  mass error {ss.mass_error(X.mean(0), C.case):.1e}{'' if differs else '   (SAME CODE, must not be rejected)'}")
        se = C.sd / C.n**0.5
        for R in [r for r in (8, 16, 32, 100, 150) if r <= len(X)]:
            for short in ([1.0, QUICK[name] / S] if R == 16 else [1.0]):
                n = 1 if R == len(X) and short == 1 else draws // (5 if C.snaps > 1 else 1)
                v, hits, both = [], [], []
                for _ in range(n):
                    Y = X[rng.permutation(len(X))[:R]]
                    if short != 1:                # drawn with replacement, so that the mean gets the larger noise too
                        m = X.mean(0)
                        Y = m + (X[rng.integers(0, len(X), R)] - m) / short**0.5
                    v.append(C.spec(Y, C.mean, se)[0])
                    hits.append(flags(cal[name], ref, Y, rel * short))
                f = lambda s: np.mean([x == s for x in v])
                print(f"    {R:3d} replicas x {S*short:<8.0f} spec FAIL {f('FAIL'):4.2f} INCONCLUSIVE {f('INCONCLUSIVE'):4.2f} | same code {np.mean([bool(h) for h in hits]):4.2f}"
                      f"  (" + " ".join(f"{t} {np.mean([t in h for h in hits]):.2f}" for t in ss.TESTS) + ")" +
                      ("   [one draw: all replicas]" if n == 1 else "   [the size of 'quick', scatter blown up to emulate the shorter replicas]" if short != 1 else ""), flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("what", choices=["critical", "samples", "false-alarm", "detect", "sensitivity"])
    ap.add_argument("--case", action="append", choices=ss.CASES)
    ap.add_argument("--draws", type=int, default=40000, help="splits per steady case; a tenth of it for the transient")
    a = ap.parse_args()
    rng = np.random.default_rng(20101221)
    cal = json.loads(ss.CALIBRATION.read_text()) if ss.CALIBRATION.exists() else {"cases": {}}
    cases = {}
    for name in a.case or ss.CASES:
        C = Case(name)
        if a.what == "critical":
            cal["alpha_case"], cal["tests"] = ss.ALPHA_CASE, ss.TESTS
            cal["cases"][name] = cmd_critical(C, rng, a.draws)
            ss.CALIBRATION.write_text(json.dumps(cal) + "\n")
        elif a.what == "samples":
            cmd_samples(C, rng, a.draws)
        elif a.what == "false-alarm":
            cmd_false_alarm(C, rng, a.draws)
            cmd_same_code_false_alarm(C, rng, a.draws, cal["cases"][name])
        elif a.what == "sensitivity":
            cmd_sensitivity(C, rng, cal["cases"][name])
        else:
            cases[name] = C
    if a.what == "detect":
        cmd_detect(cases, rng, cal["cases"])


if __name__ == "__main__":
    main()
