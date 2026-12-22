#!/usr/bin/env python3
"""The old Java code behind the interface of run_suite.py (specs/validation-spec.md section 3).

  run_case_java.py <case.json> <out-file> --seed S --replicas R --samples N --workers W [--src DIR]

Uses the same patched copy (exact division for velocity) and the same input as run_java_check.py.
--src: folder containing edu/, to test a changed copy of the old code. Memory: up to 600 MB per worker."""
import argparse, hashlib, json, shutil, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import make_references as mr
import run_java_check as rj

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("case"); ap.add_argument("out", type=Path)
ap.add_argument("--seed", type=int, required=True); ap.add_argument("--replicas", type=int, required=True)
ap.add_argument("--samples", type=int, required=True); ap.add_argument("--workers", type=int, default=1)
ap.add_argument("--src", type=Path, default=rj.SRC)
a = ap.parse_args()
if a.replicas < 2:
    sys.exit("at least 2 replicas are needed for an error bar")
case = json.loads(Path(a.case).read_text())
p, steady = case["parameters"], case["kind"] == "steady"
rj.SRC = a.src.resolve()
source = b"".join(f.read_bytes() for f in sorted(rj.SRC.glob("edu/**/*.java")))
rj.OUT = rj.ROOT / "runs/suite/java_build" / hashlib.sha256(source).hexdigest()[:12]
rj.OUT.mkdir(parents=True, exist_ok=True)
cls = rj.build()
rj.OUT = Path(str(a.out.resolve()) + ".replicas")
shutil.rmtree(rj.OUT, ignore_errors=True)
# steady: the old code samples the steps after start+1, so this gives exactly N samples
steps = p["steady_sampling_starts_at_step"] + 1 + a.samples if steady else None
jobs = [(case["name"], r, steps, 1 if steady else a.samples, a.seed + r, p, cls) for r in range(a.replicas)]
with ThreadPoolExecutor(a.workers) as ex:
    for msg in ex.map(rj.run, jobs):
        print(msg, flush=True)
        if msg.startswith("FAIL"):
            sys.exit(1)
rows, n, _ = mr.final_code_rows(case["name"], case["kind"], p["cells"], p["transient_snapshots"], rj.OUT / case["name"])
assert n == a.replicas
mr.write_rows(a.out, ["snapshot", "cell", "y_over_height"] + [x for q in mr.QUANT for x in (q, q + "_err")] + ["samples"], rows)
shutil.rmtree(rj.OUT)
