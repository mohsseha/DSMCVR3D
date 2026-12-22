#!/usr/bin/env python3
"""Compares the new code with replicas of the old code at other settings (runs/variants/<tag>, made by run_variant.py):
other numbers of particles per cell and of neighbours, variance-reduced or plain.

  check_variants.py <run-case command> <tag> ... [--factor F] [--seed S]

For each tag it runs the same case with the same numbers of steps and F times as many replicas (default 2), and prints per
quantity the differences in error bars (rms and worst over the cells; the errors of both codes combined) and in % of the
signal of final_code.csv. Results go to runs/fastjava/variants/."""
import argparse, csv, gzip, json, shlex, subprocess, sys, time
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools/validation"))
from compare import QUANT, read, table

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("command"); ap.add_argument("tags", nargs="+")
ap.add_argument("--factor", type=int, default=2); ap.add_argument("--seed", type=int, default=70000000)
ap.add_argument("--workers", type=int, default=8)
a = ap.parse_args()
out = ROOT / "runs/fastjava/variants"; out.mkdir(parents=True, exist_ok=True)
for it, tag in enumerate(a.tags):
    folder = next(p for p in (ROOT / "runs/variants" / tag).iterdir() if p.is_dir() and list(p.glob("*.txt.gz")))
    name = folder.name
    case = json.loads((ROOT / "references" / name / "case.json").read_text())
    case = {k: case[k] for k in ("name", "tier", "kind", "description", "parameters", "derived", "units", "columns")}
    p = case["parameters"]
    rep, par = [], {}
    for f in sorted(folder.glob("*.txt.gz")):
        rows = []
        for line in gzip.open(f, "rt"):
            w = line.split()
            if w and w[0] == "P": par[w[1]] = w[2]
            if w and w[0] == "SS": rows.append([float(x) for x in w[2:12]])
        rep.append(rows)
    plain = par["regularDSMC"] == "true"
    X = np.array(rep)[:, :, 5:10] if plain else np.array(rep)[:, :, :5]
    p["particles_per_cell"], p["neighbours_per_kernel"] = int(par["pkPerCell"]), int(par["PKS_EPS"])
    p["steady_sampling_starts_at_step"] = int(par["startSSSampling"])
    samples = int(par["totalSteps"]) - 1 - int(par["startSSSampling"])
    cf, res = out / f"{tag}.json", out / f"{tag}.csv"
    cf.write_text(json.dumps(case, indent=1))
    t0 = time.time()
    subprocess.run(shlex.split(a.command) + (["--mode", "dsmc"] if plain else []) + [str(cf), str(res), "--seed", str(a.seed + 1000 * it), "--replicas",
                   str(a.factor * len(X)), "--samples", str(samples), "--workers", str(a.workers)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    sec = time.time() - t0
    new, err = read(res)
    keys = [("steady", c) for c in range(p["cells"])]
    N, NE, R, RE = table(keys, new), table(keys, err), X.mean(0), X.std(0, ddof=1) / len(X)**0.5
    F, FE = (table(keys, x) for x in read(ROOT / "references" / name / "final_code.csv"))
    signal = np.abs(F - np.array([p["reference_number_density_per_m3"], 0, 0, p["reference_temperature_K"], 0])).max(0)
    S = np.sqrt(NE**2 + RE**2); z = (N - R) / S
    noise = np.sqrt((NE**2).sum(0) * a.factor / (RE**2).sum(0))
    print(f"{tag}: {'plain' if plain else 'VR'}, {p['particles_per_cell']} per cell, {p['neighbours_per_kernel']} neighbours, {len(X)} old and {a.factor * len(X)} new replicas, {sec:.0f} s")
    for j, q in enumerate(QUANT):
        print(f"    {q:12s} rms {np.sqrt((z[:, j]**2).mean()):5.2f}  worst {np.abs(z[:, j]).max():5.2f} error bars   worst {100 * np.abs(N[:, j] - R[:, j]).max() / signal[j]:7.2f} %  (3 bars {300 * S[:, j].max() / signal[j]:7.2f} %)   noise ratio {noise[j]:.2f}", flush=True)
