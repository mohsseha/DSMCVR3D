#!/usr/bin/env python3
"""Validation suite: run a code on the four reference cases and say whether it is the same method.

  run_suite.py quick --code "<command>"      a few minutes for a code 10 times faster than the old one
  run_suite.py full  --code "<command>"      enough samples for a real verdict at 1% of signal

The command is called twice per case, with different seeds, as
  <command> <case.json> <out-file> --seed S --replicas R --samples N --workers W
or, if it contains {case} {out} {seed} {replicas} {samples} {workers}, with those filled in.
  replicas  independent runs; replica i must use a random stream fixed by S + i
  samples   per replica: sampled steps after "steady_sampling_starts_at_step" in a steady case,
            ensembles (complete runs from the initial state) in the transient case
Output: CSV with the columns of references/<case>/final_code.csv; "samples" = replicas x samples.

TWO SEPARATE ANSWERS PER CASE
  spec       PASS / FAIL / INCONCLUSIVE exactly as in specs/validation-spec.md section 4 (compare.judge)
  same code  a calibrated test, in error bars instead of % of signal (suite_stats.py). It tells a FAIL
             from chance and sees real shifts too small, or data too few, for the 1% rule.

LOST REPLICAS. In rare replicas the weights grow without limit and no result is possible, in the original code as well. Without
--allow-lost the code must fail then, and the case ends in ERROR. With it the code is also given --skip-diverged: it leaves such replicas
out, and its column "samples" is (replicas left) x samples. The suite then compares the number lost with the original's (none in
the reference runs) by Fisher's exact test, with the false-alarm rate of the same-code test, 1 in 100; a rejection means DIFFERENT.

RESULT AND EXIT CODE (worst case counts; the run stops at the first one marked *)
  0  PASS          all four cases: spec PASS and same-code test not rejected
  1  FAIL *        spec FAIL, or total mass not conserved
  2  INCONCLUSIVE  nothing wrong seen, but the data do not support a pass (the normal good end of "quick")
  3  DIFFERENT *   same-code test rejects although the 1% rule does not
  4  ERROR *       crash, timeout, NaN, missing rows or other broken output, wrong usage; no verdict
  5  INCOMPLETE    all requested cases pass, but not all four were requested

HOW MANY SAMPLES (calibrate_suite.py samples; full table there)
A verdict needs 3*sqrt(new_error^2 + reference_error^2) < 1% of signal in the worst row, so with s = noise
of one reference replica in % of signal and n reference replicas, R > (3s)^2 / (1 - (3s)^2/n):
                    reference   3s, worst judged   least R      inconclusive less than   used by "full"
                    n x samples quantity           (samples)    1 time in 100 at
  Kn 10 steady      96 x 59999   3.5% heat flux    14 (8.2e5)   32 (1.9e6)                32 (1.9e6 sampled steps)
  Kn 1 steady      144 x 299199  5.5% heat flux    39 (1.2e7)   64 (1.9e7)                80 (2.4e7 sampled steps)
  Kn 0.1 steady     96 x 19199   5.0% heat flux    34 (6.6e5)   64 (1.2e6)                64 (1.2e6 sampled steps)
  transient        600 x 10     10.0% heat flux   121 (1.2e3)   200 (2.0e3)              320 (3.2e3 ensembles)
The transient needs more than a conclusive result: with 1500 ensembles a correct code breaks the fail rule by
chance 30 times in 100, with 2000 8 in 100, with 3000 none in 400 draws. In the steady cases it stays below 1 in 100.
"quick" has 1/30, 1/50, 1/32 and 1/20 of the samples of "full"; it is always INCONCLUSIVE for a correct code.
Its transient replicas have 10 ensembles like the reference: the first ensembles are noisier, and with 5 the original
code itself was rejected.
Replicas have the length of the reference replicas in "full", so that start-up effects are the same.
"""
import argparse, csv, hashlib, json, math, os, resource, shlex, signal, subprocess, sys, time, traceback
from pathlib import Path
import numpy as np
from compare import judge, overall_verdict, QUANT, read, table
import suite_stats as ss
from suite_stats import BadOutput

ROOT = ss.ROOT
# case -> (replicas, samples per replica). Replicas are split over two calls.
LEVELS = {
    "quick": {"tier1_kn10_couette_heating": (16, 4000), "tier2_kn1_couette": (16, 30000),
              "tier2_kn0.1_couette_heating": (16, 2400), "tier3_kn0.1_transient_temperature_step": (16, 10)},
    "full": {"tier1_kn10_couette_heating": (32, 59999), "tier2_kn1_couette": (80, 299199),
             "tier2_kn0.1_couette_heating": (64, 19199), "tier3_kn0.1_transient_temperature_step": (320, 10)},
}
QUICK_START = {"tier1_kn10_couette_heating": 4000}
# CHOICE, quick only: tier 1 starts sampling at step 4,000 instead of 40,000, which would be 90% of its cost.
# 4,000 steps are 40 mean collision times and about 400 wall-to-wall flights.
SEED0 = 10_000_000            # first seed; case k uses SEED0 + k*100000 onwards. Fixed, so that a rerun repeats the result.
# Old code, seconds of one core per time step with 8 running (median over the reference replicas). Only used for the timeout.
OLD_SECONDS_PER_STEP = {"tier1_kn10_couette_heating": 2835 / 100000, "tier2_kn1_couette": 740 / 300000,
                        "tier2_kn0.1_couette_heating": 2945 / 20000, "tier3_kn0.1_transient_temperature_step": 721 / 950}
EXIT = {"PASS": 0, "FAIL": 1, "INCONCLUSIVE": 2, "DIFFERENT": 3, "ERROR": 4, "INCOMPLETE": 5}
SEVERITY = ["PASS", "INCONCLUSIVE", "DIFFERENT", "FAIL", "ERROR"]


class Parser(argparse.ArgumentParser):
    def error(self, message):               # argparse would exit with 2, which means INCONCLUSIVE here
        self.print_usage(sys.stderr)
        self.exit(EXIT["ERROR"], f"error: {message}\n")


def sh(*cmd):
    return subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True).stdout


def git_state():
    """Commit, and a fingerprint of everything uncommitted (tracked changes and untracked files)."""
    h = hashlib.sha256(sh("git", "diff", "HEAD", "--submodule=diff").encode())
    status = sh("git", "status", "--porcelain")
    for f in sorted(sh("git", "ls-files", "--others", "--exclude-standard").splitlines()):
        p = ROOT / f
        h.update(f.encode())
        if p.is_file() and p.stat().st_size < 5e6:
            h.update(p.read_bytes())
    return {"commit": sh("git", "rev-parse", "HEAD").strip(), "uncommitted_changes": bool(status.strip()),
            "uncommitted_sha256": h.hexdigest() if status.strip() else None}


def command(template, **kw):
    if "{case}" in template:
        return [a.format(**kw) for a in shlex.split(template)]
    return shlex.split(template) + [str(kw["case"]), str(kw["out"]), "--seed", str(kw["seed"]), "--replicas",
                                    str(kw["replicas"]), "--samples", str(kw["samples"]), "--workers", str(kw["workers"])]


def call(cmd, log, timeout):
    """Run the code; kill it and its children on timeout or interrupt."""
    with open(log, "w") as fh:
        try:
            p = subprocess.Popen(cmd, stdout=fh, stderr=subprocess.STDOUT, start_new_session=True)
        except OSError as e:
            raise BadOutput(f"cannot start the code: {e}")
        try:
            rc = p.wait(timeout)
        except BaseException as e:
            os.killpg(p.pid, signal.SIGKILL); p.wait()
            if isinstance(e, subprocess.TimeoutExpired):
                raise BadOutput(f"no result after {timeout:.0f} s (time limit), stopped")
            raise
    if rc != 0:
        tail = " | ".join(Path(log).read_text(errors="replace").strip().splitlines()[-3:])
        raise BadOutput(f"exit code {rc}: {tail[-300:]}")


def reference_seeds():
    out = []
    for c in ss.CASES:
        info = json.loads((ROOT / "references" / c / "case.json").read_text())["reference_sets"]["final_code"]
        lo, hi = (int(x) for x in info["seeds"].split(" to "))
        out.append((lo, hi))
    return out


def run_case(name, a, cal, folder):
    d = ROOT / "references" / name
    full_case = json.loads((d / "case.json").read_text())
    start = full_case["parameters"]["steady_sampling_starts_at_step"]
    # The code gets a copy without any link to the reference results.
    case = {k: full_case[k] for k in ("name", "tier", "kind", "description", "parameters", "derived", "units", "columns")}
    reps, samples = LEVELS[a.level][name]
    reps, samples = a.replicas or reps, a.samples or samples
    steady = case["kind"] == "steady"
    if steady and a.level == "quick" and name in QUICK_START:
        start = case["parameters"]["steady_sampling_starts_at_step"] = QUICK_START[name]
    work = folder / name
    work.mkdir()
    (work / "case.json").write_text(json.dumps(case, indent=2) + "\n")
    half = reps // 2
    seed0 = a.seed + 100000 * ss.CASES.index(name)
    res = {"case": name, "status": "ERROR", "replicas": 2 * half, "samples_per_replica": samples, "samples": 2 * half * samples,
           "seeds": [seed0, seed0 + 2 * half - 1], "sampling_starts_at_step": start if steady else None, "notes": []}
    for lo, hi in reference_seeds():
        if seed0 <= hi and seed0 + 2 * half - 1 >= lo:
            res["error"] = f"seeds overlap the reference seeds {lo} to {hi}: the comparison would not be independent"
            return res
    steps = start + samples if steady else samples * case["parameters"]["total_steps"]
    timeout = a.timeout or 120 + 3 * OLD_SECONDS_PER_STEP[name] * steps * math.ceil(half / a.workers)
    t0, u0 = time.time(), resource.getrusage(resource.RUSAGE_CHILDREN)
    try:
        halves, left = [], []
        for b in range(2):
            out = work / f"half{b + 1}.csv"
            cmd = command(a.code, case=work / "case.json", out=out, seed=seed0 + b * half, replicas=half, samples=samples, workers=a.workers)
            if a.allow_lost:
                cmd.append("--skip-diverged")
            call(cmd, work / f"half{b + 1}.log", timeout)
            left.append(ss.replicas_left(out, half, samples) if a.allow_lost else half)
            halves.append(ss.read_strict(out, case, left[-1] * samples))
    except (BadOutput, UnicodeDecodeError, csv.Error) as e:
        res["error"] = str(e)
    u1 = resource.getrusage(resource.RUSAGE_CHILDREN)
    res["wall_seconds"] = round(time.time() - t0, 1)
    res["cpu_seconds"] = round(u1.ru_utime + u1.ru_stime - u0.ru_utime - u0.ru_stime, 1)
    if "error" in res:
        return res
    res["lost"] = res["replicas"] - sum(left)
    res["samples"] = sum(left) * samples
    evaluate(res, case, full_case, d, halves, left, cal, a.dsmc)
    return res


def evaluate(res, case, full_case, d, halves, left, cal, dsmc):
    """Fill in checks, spec verdict, same-code test and status."""
    p, keys = case["parameters"], ss.expected_keys(case)
    F, FE = ss.read_strict(d / "final_code.csv", full_case)
    (x1, e1), (x2, e2) = halves
    a, b = left[0] / sum(left), left[1] / sum(left)
    N, NE = a * x1 + b * x2, np.sqrt((a * e1)**2 + (b * e2)**2)
    cells = p["cells"]
    ref = ss.Reference(F, FE * cal["replicas"]**0.5, cal["replicas"], cells, len(keys) // cells, cal["mode_cov"])

    # exact checks
    noisy = ref.use
    for what, bad in (("the two calls gave the same numbers: the seed is ignored", (x1 == x2)[noisy].mean() > 0.01),
                      ("the output repeats the reference values", max((x == F)[noisy].mean() for x in (x1, x2)) > 0.01),
                      ("error bars are zero where the reference has noise", min((e[noisy].min() for e in (e1, e2))) <= 0)):
        if bad:
            res["error"] = what
            return
    res["mass_error"] = max(ss.mass_error(x, case) for x in (x1, x2))

    # 1. the agreed verdict
    eq = np.array([p["reference_number_density_per_m3"], 0, 0, p["reference_temperature_K"], 0])
    J = judge(N, NE, F, FE, F, FE, eq)
    res["spec_verdict"] = overall_verdict([j["verdict"] for j in J])

    # 2. the separate same-code test
    s = ss.same_code_stats(ref, halves, res["samples"] / cal["samples_per_replica"])
    crit = ss.critical(cal, sum(left))
    res["same_code"] = {"rejected": None if crit is None else [t for t in ss.TESTS if s[t] > crit[t]],
                        "tests": {t: {"value": s[t], "critical": crit and crit[t]} for t in ss.TESTS},
                        "worst_row": {"snapshot": keys[s["_where"][0]][0], "cell": keys[s["_where"][0]][1], "quantity": QUANT[s["_where"][1]]}}
    if res["lost"]:
        # none of the reference replicas was lost: their seeds have no gaps
        p_lost = ss.fisher(0, cal["replicas"], res["lost"], res["replicas"])
        res["notes"].append(f"{res['lost']} of {res['replicas']} replicas lost, weights ran away; original code 0 of {cal['replicas']}; p = {p_lost:.2f}")
        if p_lost < ss.ALPHA_CASE:
            res["same_code"]["rejected"] = (res["same_code"]["rejected"] or []) + ["lost"]
    if crit is None:
        res["notes"].append(f"same-code test not available below {min(map(int, cal['critical']['max_z']))} replicas")

    D = table(keys, read(d / "dsmc.csv")[0]) if dsmc else None
    res["quantities"] = []
    for j, r in enumerate(J):
        k = int(np.abs(r["diff"]).argmax())
        q = {"quantity": r["quantity"], "verdict": r["verdict"] or "not judged (weak signal)",
             "worst_percent": float(abs(r["diff"][k])), "worst_at": {"snapshot": keys[k][0], "cell": keys[k][1]},
             "rms_percent": float(np.sqrt((r["diff"]**2).mean())), "three_error_bars_percent": float(r["bars"].max()),
             "rows_breaking_fail_rule": r["rows_breaking_fail_rule"], "rms_in_error_bars": s["_rms"][j], "noise_ratio": s["_noise_ratio"][j]}
        if dsmc:
            q["worst_percent_from_dsmc"] = float(100 * np.abs(N[:, j] - D[:, j]).max() / r["signal"])
            q["final_code_worst_percent_from_dsmc"] = float(100 * np.abs(F[:, j] - D[:, j]).max() / r["signal"])
        res["quantities"].append(q)

    rejected = res["same_code"]["rejected"]
    if res["mass_error"] > ss.MASS_TOL:
        res["status"] = "FAIL"
        res["notes"].append(f"total mass is off by {res['mass_error']:.1e} (limit {ss.MASS_TOL:.0e}; the final code conserves it to rounding)")
    elif res["spec_verdict"] == "FAIL":
        res["status"] = "FAIL"
        res["notes"].append("the same-code test rejects too: not chance" if rejected else
                            "the same-code test does NOT reject: may be a chance exceedance. Rerun this case with --seed and more --replicas"
                            if crit else "too few replicas to tell from chance")
    elif rejected:
        res["status"] = "DIFFERENT"
        res["notes"].append("the 1% rule is not broken, but the result is not statistically the final code's")
    elif crit is None and res["spec_verdict"] == "PASS":
        res["status"] = "INCONCLUSIVE"
    else:
        res["status"] = res["spec_verdict"]
    for t, text in (("modes_low", "closer to the reference than chance allows: is it really independent of it?"),
                    ("scatter", "the two halves differ more than their error bars allow: error bars too small or replicas not independent"),
                    ("noise", "noise per sample differs from the final code (ratios in the last column)")):
        if rejected and t in rejected:
            res["notes"].append(text)


def report(S):
    L = [f"VALIDATION SUITE  level {S['level']}   RESULT: {S['result']}" + ("" if S["complete"] else "   (stopped or still running)"),
         f"{S['started']}   commit {S['git']['commit'][:10]}" + (" + uncommitted changes" if S["git"]["uncommitted_changes"] else ""),
         f"code: {S['code']}",
         "reference: final_code.csv (same-algorithm mode). Differences in % of signal, worst row.", ""]
    for r in S["cases"]:
        if r["status"] == "NOT RUN":
            L.append(f"{r['case']}: NOT RUN"); continue
        L.append(f"{r['case']}: {r['status']}")
        L.append(f"  {r['replicas']} replicas x {r['samples_per_replica']} samples, seeds {r['seeds'][0]}-{r['seeds'][1]}, "
                 f"wall {r.get('wall_seconds', 0):.0f} s, CPU {r.get('cpu_seconds', 0):.0f} s")
        if "error" in r:
            L.append(f"  ERROR: {r['error']}"); continue
        L.append(f"  spec verdict: {r['spec_verdict']}      mass error {r['mass_error']:.0e}")
        dsmc = "worst_percent_from_dsmc" in r["quantities"][0]
        L.append(f"    {'quantity':12s} {'worst':>7s} {'3 bars':>7s} {'verdict':>13s} {'rows over':>9s}  {'rms/bar':>7s} {'noise ratio':>11s}" + ("  from DSMC (final code)" if dsmc else ""))
        for q in r["quantities"]:
            judged = "not judged" not in q["verdict"]
            L.append(f"    {q['quantity']:12s} " + (f"{q['worst_percent']:6.2f}% {q['three_error_bars_percent']:6.2f}% {q['verdict']:>13s} {q['rows_breaking_fail_rule']:9d}"
                     if judged else f"{'weak signal, not judged at 1%':>39s}") + f"  {q['rms_in_error_bars']:7.2f} {q['noise_ratio']:11.2f}"
                     + (f"  {q['worst_percent_from_dsmc']:6.2f}% ({q['final_code_worst_percent_from_dsmc']:.2f}%)" if dsmc and judged else ""))
        c = r["same_code"]
        verdict = "not available" if c["rejected"] is None else "REJECTED by " + ", ".join(c["rejected"]) if c["rejected"] else "not rejected"
        L.append(f"  same-code test: {verdict}")
        if c["rejected"] is not None:
            L.append("    value/limit: " + "  ".join(f"{t} {abs(v['value']):.3g}/{'at least ' if t == 'modes_low' else ''}{abs(v['critical']):.3g}" for t, v in c["tests"].items() if v["critical"] is not None))
        L += [f"  note: {n}" for n in r["notes"]]
    L += ["", f"RESULT: {S['result']}  (exit code {EXIT[S['result']]})   total wall {S['wall_seconds']:.0f} s"]
    if S["result"] == "INCONCLUSIVE":
        L.append("No difference seen, but this is not a pass: too few samples for a verdict at 1% of signal.")
    return "\n".join(L) + "\n"


def main():
    ap = Parser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("level", choices=LEVELS)
    ap.add_argument("--code", required=True, metavar="COMMAND", help="the code under test")
    ap.add_argument("--workers", type=int, default=os.cpu_count())
    ap.add_argument("--keep-going", action="store_true", help="run all cases even after a failure")
    ap.add_argument("--case", action="append", choices=ss.CASES, help="only this case (repeatable); can then end at best as INCOMPLETE")
    ap.add_argument("--allow-lost", action="store_true", help="replicas whose weights ran away are left out and counted, see above")
    ap.add_argument("--dsmc", action="store_true", help="also show the distance from plain DSMC, beside the final code's")
    ap.add_argument("--seed", type=int, default=SEED0, help=f"first seed (default {SEED0}); change it to repeat with fresh random numbers")
    ap.add_argument("--replicas", type=int, help="override, all cases (even number)")
    ap.add_argument("--samples", type=int, help="override samples per replica, all cases")
    ap.add_argument("--timeout", type=float, help="seconds per call (default: 3 times what the old code would need)")
    ap.add_argument("--out", type=Path, help="new folder for the report (default runs/suite/<time>_<level>)")
    a = ap.parse_args()
    if a.replicas is not None and (a.replicas < 4 or a.replicas % 2):
        ap.error("--replicas must be even and at least 4")
    if (a.samples is not None and a.samples < 1) or a.workers < 1:
        ap.error("--samples and --workers must be positive")

    chosen = [c for c in ss.CASES if not a.case or c in a.case]
    cal = ss.load_calibration()["cases"]
    for c in chosen:
        sha = hashlib.sha256((ROOT / "references" / c / "final_code.csv").read_bytes()).hexdigest()
        if c not in cal or sha != cal[c]["reference_sha256"]:
            print(f"{c}: final_code.csv is not the one the suite was calibrated with; run calibrate_suite.py critical", file=sys.stderr)
            sys.exit(EXIT["ERROR"])
    folder = a.out or ROOT / "runs/suite" / f"{time.strftime('%Y-%m-%d_%H%M%S')}_{a.level}"
    folder.mkdir(parents=True)              # refuses to overwrite an earlier report
    folder = folder.resolve()
    t0 = time.time()
    S = {"result": "ERROR", "exit_code": 4, "complete": False, "level": a.level, "started": time.strftime("%Y-%m-%d %H:%M:%S"),
         "code": a.code, "reference": "final_code", "git": git_state(), "workers": a.workers, "load_average_at_start": os.getloadavg()[0],
         "wall_seconds": 0.0, "cases": [{"case": c, "status": "NOT RUN"} for c in ss.CASES]}

    def save():
        S["wall_seconds"] = round(time.time() - t0, 1)
        for name, text in (("report.json", json.dumps(S, indent=1) + "\n"), ("report.txt", report(S))):
            (folder / (name + ".tmp")).write_text(text)
            (folder / (name + ".tmp")).replace(folder / name)

    save()
    for c in chosen:
        print(f"{time.strftime('%H:%M:%S')} running {c} ...", file=sys.stderr, flush=True)
        r = run_case(c, a, cal[c], folder)
        S["cases"][ss.CASES.index(c)] = r
        save()
        if r["status"] in ("FAIL", "DIFFERENT", "ERROR") and not a.keep_going:
            break
    done = [r["status"] for r in S["cases"] if r["status"] != "NOT RUN"]
    worst = max(done, key=SEVERITY.index)
    S["result"] = "INCOMPLETE" if worst == "PASS" and len(done) < len(ss.CASES) else worst
    S["exit_code"], S["complete"] = EXIT[S["result"]], True
    save()
    print(report(S) + f"report: {folder}/report.txt and report.json")
    sys.exit(S["exit_code"])


if __name__ == "__main__":
    try:
        main()
    except Exception:                       # Python would exit with 1, which means FAIL here
        traceback.print_exc()
        sys.exit(EXIT["ERROR"])
