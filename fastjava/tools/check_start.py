#!/usr/bin/env python3
"""Starts away from equilibrium ("initial_state" in the case file): is the physics right? Less than a minute.

  check_start.py [--seed S]

That every step follows the original's rules from such starts is tested elsewhere (test.sh, random_settings.py --starts). Here:
1. The first snapshot, taken after a very short flight, shows the density, velocity and temperature that were asked for.
2. A profile that decays between moving, heated walls: the variance-reduced method against plain DSMC, resolved in time.
3. Two streams in a uniform gas: density and temperature stay, and the difference between the temperatures along and across the streams
   decays at the rate that theory gives for hard spheres, (4/5)/(mean collision time) at the start.
Numbers are in standard errors, from the scatter of the replicas. Exit code 0: nothing beyond chance."""
import argparse, csv, json, math, subprocess, sys, tempfile
from pathlib import Path
import numpy as np

RUN = Path(__file__).resolve().parents[1] / "run-case"
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--seed", type=int, default=1)
a = ap.parse_args()
tmp = tempfile.TemporaryDirectory(); T = Path(tmp.name)
bad = 0


def case(kn, cells, pk, dt, snapshots, wall=0.0, dT=0.0, nb=10, **more):
    return {"name": "start", "kind": "transient", "parameters": {
        "knudsen": kn, "cells": cells, "particles_per_cell": pk, "neighbours_per_kernel": nb, "time_step_over_mean_collision_time": dt, "wall_speed_over_most_probable_speed": wall,
        "wall_temperature_top_K": 300.0 + dT, "wall_temperature_bottom_K": 300.0 - dT, "reference_temperature_K": 300.0, "reference_number_density_per_m3": 1.4e17,
        "molecular_mass_kg": 5e-26, "total_steps": snapshots, "transient_snapshots": snapshots, "steady_sampling_starts_at_step": snapshots, **more}}


def run(c, mode, replicas, samples, seed):
    """{quantity: (mean, error)}, arrays snapshot x cell, in units of the reference state"""
    f = T / "case.json"; f.write_text(json.dumps(c))
    r = subprocess.run([str(RUN), "--mode", mode, str(f), str(T / "a.csv"), "--moments", str(T / "b.csv"), "--seed", str(a.seed * 1000000 + seed), "--replicas", str(replicas), "--samples", str(samples)],
                       capture_output=True, text=True)
    if r.returncode:
        sys.exit(r.stderr[-1500:])
    v = math.sqrt(2 * 1.3806503e-23 * 300 / 5e-26)
    unit = {"density": 1.4e17, "velocity_x": v, "velocity_y": v, "temperature": 300, "heat_flux_y": 0.5 * 5e-26 * 1.4e17 * v**3, "temperature_y": 300, "pressure_xy": 5e-26 * 1.4e17 * v * v}
    out = {}
    for name in ("a.csv", "b.csv"):
        rows = list(csv.DictReader(open(T / name)))
        for q in unit:
            if q in rows[0]:
                x = np.array([[float(l[q]), float(l[q + "_err"])] for l in rows]).reshape(-1, c["parameters"]["cells"], 2) / unit[q]
                out[q] = (x[..., 0], x[..., 1])
    return out


def judge(what, z, count=1):
    """z in standard errors; limit: 1 false alarm in 1000 for the largest of `count`"""
    from statistics import NormalDist
    global bad
    limit = NormalDist().inv_cdf(1 - 0.0005 / count)
    ok = abs(z) < limit
    bad += not ok
    print(f"{'ok   ' if ok else 'FAIL '} {what}: {z:.1f} standard errors, limit {limit:.1f}", flush=True)


# 1 ---------------------------------------------------------------
K = 8
n, t, u = [0.8, 0.9, 1.0, 1.1, 1.2, 1.1, 1.0, 0.9], [330, 320, 310, 300, 290, 280, 270, 300], [0.1, 0.1, 0.0, -0.1, -0.1, 0.05, 0.0, 0.02]
c = case(1, K, 1000, 1e-6, 1, initial_state={"density_over_mean": n, "temperature_K": t, "velocity_x_over_most_probable_speed": u, "velocity_y_over_most_probable_speed": 0.05})
want = {"density": np.array(n) / np.mean(n), "temperature": np.array(t) / 300, "velocity_x": np.array(u), "velocity_y": np.full(K, 0.05), "temperature_y": np.array(t) / 300}
for i, mode in enumerate(("vr", "dsmc")):
    r = run(c, mode, 64, 200, 1000 * i)
    # ratios of averages over few particles have a bias of the order 1/(all samples), far below the error
    z = np.array([(r[q][0][0] - w) / r[q][1][0] for q, w in want.items()])
    judge(f"{mode}: first snapshot against the profile asked for, largest of {z.size}", np.abs(z).max(), z.size)

# 2 ---------------------------------------------------------------
# The method has a bias that shrinks with more particles (in the density here 0.12% of the reference at 250 per cell, 0.06% at 1,000, 0.02% at 4,000; LOG.md 33), plain DSMC does not
decay = lambda pk: case(0.5, 16, pk, 0.1, 40, wall=0.05, dT=5, initial_state={
    "density_over_mean": [1 + 0.1 * math.cos(math.pi * (k + 0.5) / 16) for k in range(16)], "temperature_K": [300 - 30 * math.cos(math.pi * (k + 0.5) / 16) for k in range(16)],
    "velocity_x_over_most_probable_speed": [0.1 * math.sin(math.pi * (k + 0.5) / 16) for k in range(16)]})
vr, plain = run(decay(10000), "vr", 96, 2, 2000), run(decay(2000), "dsmc", 384, 12, 3000)
base = {"density": 1, "temperature": 1, "temperature_y": 1}
for q in vr:
    x, y = plain[q][0] - base.get(q, 0), vr[q][0] - base.get(q, 0)
    e = np.hypot(vr[q][1], plain[q][1])
    z = (y - x) / e
    print(f"      {q}: size of the signal {100 * np.abs(y).max():.2f}%, rms difference {100 * np.sqrt(np.mean((y - x)**2)):.3f}% where errors make {100 * np.sqrt(np.mean(e**2)):.3f}%")
    judge(f"decaying profile, {q}, variance-reduced against plain DSMC, largest of {z.size}", np.abs(z).max(), z.size)

# 3 ---------------------------------------------------------------
dt = 0.05
c = case(1, 1, 4000, dt, 21, homogeneous=True, initial_state={"stream_speed_over_most_probable_speed": 0.2})
for i, mode in enumerate(("vr", "dsmc")):
    r = run(c, mode, 256, 12 if mode == "vr" else 40, 4000 + 1000 * i)
    T0 = 1 + 2 / 3 * 0.2**2
    judge(f"{mode}: two streams, temperature stays at its value", float(np.abs((r['temperature'][0] - T0) / r['temperature'][1]).max()), 21)
    A = 3 * (r["temperature"][0][:, 0] - r["temperature_y"][0][:, 0])                       # T_x - T_y, as T = (T_x + T_y + T_z)/3 and T_z = T_y
    judge(f"{mode}: two streams, T_x - T_y at the start", (A[0] - 2 * 0.2**2) / (3 * r["temperature_y"][1][0, 0]))
    eA = 3 * r["temperature_y"][1][:, 0]
    s = np.arange(21) * dt
    rate, e = -math.log(A[6] / A[0]) / s[6], math.hypot(eA[6] / A[6], eA[0] / A[0]) / s[6]
    # a step of finite length: every pair collides with the rate at the beginning of the step
    want = -math.log(1 - 0.8 * dt) / dt
    print(f"      {mode}: the difference T_x - T_y falls from {A[0]:.4f} to {A[-1]:.4f} in {s[-1]:g} collision times; decay rate over the first {s[6]:g}: {rate:.3f} +- {e:.3f}, theory {want:.3f}")
    judge(f"{mode}: two streams, decay rate", (rate - want) / e)
print("nothing beyond chance" if not bad else f"{bad} FAILED")
sys.exit(1 if bad else 0)
