#!/usr/bin/env python3
"""Run one case with changed settings and/or a changed copy of the code.
Output: runs/variants/<tag>/<case>/NNNN.txt.gz (same format as run_java_check).
"""
import argparse, json, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import run_java_check as rj

ap = argparse.ArgumentParser()
ap.add_argument("case"); ap.add_argument("tag")
ap.add_argument("--pk", type=int); ap.add_argument("--neighbours", type=int)
ap.add_argument("--replicas", type=int, default=16); ap.add_argument("--steps", type=int, help="steady cases")
ap.add_argument("--ensembles", type=int, default=1, help="transient cases: ensembles per replica (omit --steps)")
ap.add_argument("--src", help="directory containing edu/ (default: final code)")
ap.add_argument("--dsmc", action="store_true", help="plain DSMC, no variance reduction")
ap.add_argument("--workers", type=int, default=8); ap.add_argument("--seed", type=int, default=500000)
a = ap.parse_args()
params = json.load(open(rj.ROOT / "references" / a.case / "case.json"))["parameters"]
if a.pk: params["particles_per_cell"] = a.pk
if a.neighbours: params["neighbours_per_kernel"] = a.neighbours
if a.src:
    rj.SRC = Path(a.src).resolve()
    rj.OUT = rj.ROOT / "runs/variants" / a.tag          # build the changed code beside its results
    rj.OUT.mkdir(parents=True, exist_ok=True)
cls = rj.build()
rj.OUT = rj.ROOT / "runs/variants" / a.tag
rj.OUT.mkdir(parents=True, exist_ok=True)
if a.dsmc:
    orig = rj.input_txt
    rj.input_txt = lambda *x: orig(*x).replace("regularDSMC=false", "regularDSMC=true")
jobs = [(a.case, r, a.steps, a.ensembles, a.seed + r, params, cls) for r in range(a.replicas)]
with ThreadPoolExecutor(a.workers) as ex:
    for msg in ex.map(rj.run, jobs):
        print(time.strftime("%H:%M:%S"), a.tag, msg, flush=True)
