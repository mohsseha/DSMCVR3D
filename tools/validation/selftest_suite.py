#!/usr/bin/env python3
"""Does run_suite.py say the right thing? Runs it end to end on stored replicas (no simulation, about two minutes):
a correct result, results broken on purpose, and codes known to differ. Needs runs/. Exit code 0 if all as expected."""
import json, subprocess, sys, tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "runs"
K1, K01, T1, T3 = "tier2_kn1_couette", "tier2_kn0.1_couette_heating", "tier1_kn10_couette_heating", "tier3_kn0.1_transient_temperature_step"
SAMPLES = {K1: 299199, K01: 19199, T1: 59999, T3: 10}
same = "final_code_defpk6"
# label, case, folder, fault, replicas, extra options, expected statuses
TESTS = [("same code, independent replicas, too few for a verdict", K01, same, "none", 16, [], ["INCONCLUSIVE"])]
for f in ("nan", "crash", "missing_row", "duplicate_row", "extra_cell", "no_error_columns", "samples", "zero_errors", "ignore_seed", "copy_reference"):
    TESTS.append((f, K01, same, f, 16, [], ["ERROR"]))
TESTS += [
    ("hang", K01, same, "hang", 16, ["--timeout", "5"], ["ERROR"]),
    ("seeds that overlap the reference", K01, same, "none", 16, ["--seed", "100000"], ["ERROR"]),
    ("fewer than 8 replicas", K01, same, "none", 4, [], ["INCONCLUSIVE"]),
    ("total mass off by 1e-5", K01, same, "mass", 16, [], ["FAIL"]),
    ("error bars 3 times too small", K01, same, "small_errors", 16, [], ["DIFFERENT", "FAIL"]),
    ("error bars 3 times too large", K01, same, "large_errors", 16, [], ["DIFFERENT", "FAIL"]),
    ("cells in reverse order", K01, same, "reversed_cells", 16, [], ["ERROR", "DIFFERENT", "FAIL"]),
    ("not independent: the reference replicas themselves, Kn 10", T1, "java_check", "none", 96, [], ["DIFFERENT"]),
    ("not independent: the reference replicas themselves, Kn 1", K1, "java_check", "none", 144, [], ["DIFFERENT"]),
    ("archived code, Kn 1", K1, None, "none", 16, ["--samples", "59199"], ["DIFFERENT", "FAIL"]),
    ("archived code, Kn 0.1", K01, "archived_code_check/" + K01, "none", 16, [], ["DIFFERENT", "FAIL"]),
    ("archived code, transient", T3, "archived_code_check/" + T3, "none", 150, [], ["DIFFERENT", "FAIL"]),
    ("tier1_projection", T1, "variants/tier1_projection", "none", 16, [], ["DIFFERENT", "FAIL"]),
    ("kn01_projection", K01, "variants/kn01_projection", "none", 16, [], ["DIFFERENT", "FAIL"]),
    ("tier3_projection", T3, "variants/tier3_projection", "none", 150, [], ["DIFFERENT", "FAIL"])]
TESTS += [(v, K1, "variants/" + v, "none", 16, [], ["DIFFERENT", "FAIL"])
          for v in ("kn1_norenorm", "kn1_projection", "kn1_n100_s5", "kn1_n100_s2", "kn1_n100_s20", "kn1_dsmc_n100")]

bad = 0
REPLAY = f"{sys.executable} {HERE / 'run_case_replay.py'} {RUNS / 'java_check'} {{case}} {{out}} --seed {{seed}} --replicas {{replicas}} --samples {{samples}} --workers {{workers}}"
with tempfile.TemporaryDirectory() as tmp:       # whole suite on made-up results of a correct, independent code
    for i, (label, level, extra, want) in enumerate([("correct code, full", "full", [], 0), ("correct code, quick", "quick", [], 2),
                                                     ("correct code, one case only", "full", ["--case", K1], 5),
                                                     ("wrong usage", "full", ["--replicas", "x"], 4)]):
        p = subprocess.run([sys.executable, str(HERE / "run_suite.py"), level, "--out", f"{tmp}/{i}", "--code", REPLAY + " --bootstrap 1"] + extra,
                           capture_output=True, text=True)
        bad += p.returncode != want
        print(f"{'ok ' if p.returncode == want else 'BAD'} {label:58s} {'':13s} exit {p.returncode}", flush=True)
with tempfile.TemporaryDirectory() as tmp:
    for i, (label, case, folder, fault, reps, extra, want) in enumerate(TESTS):
        folder = RUNS / (folder or "archived_code_check/" + case)
        out = Path(tmp) / str(i)
        if "dsmc" in label:
            extra = ["--samples", "5999199"]
        cmd = [sys.executable, str(HERE / "run_suite.py"), "full", "--case", case, "--replicas", str(reps), "--out", str(out),
               "--code", f"{sys.executable} {HERE / 'run_case_replay.py'} {folder} {{case}} {{out}} --seed {{seed}} --replicas {{replicas}} "
                         f"--samples {{samples}} --workers {{workers}} --fault {fault}"]
        if "--samples" not in extra:
            cmd += ["--samples", str(SAMPLES[case])]
        p = subprocess.run(cmd + extra, capture_output=True, text=True)
        try:
            S = json.loads((out / "report.json").read_text())
        except FileNotFoundError:
            sys.exit(f"{label}: no report\n{p.stderr[-2000:]}")
        r = next(c for c in S["cases"] if c["case"] == case)
        ok = r["status"] in want and p.returncode == S["exit_code"] != 0
        bad += not ok
        why = r.get("error") or f"spec {r['spec_verdict']}; same code rejected by {r['same_code']['rejected']}; mass {r['mass_error']:.0e}"
        print(f"{'ok ' if ok else 'BAD'} {label:58s} {r['status']:13s} exit {p.returncode}  {why[:150]}", flush=True)
print("all as expected" if not bad else f"{bad} NOT as expected")
sys.exit(bool(bad))
