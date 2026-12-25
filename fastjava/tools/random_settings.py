#!/usr/bin/env python3
"""Exact comparison of the original code with the fast one at random settings nobody tuned anything for.

  random_settings.py [--count N] [--seed S] [--seconds T] [--workers W] [--only I] [--starts] [--restarts]

Setting i is drawn from the seed S + i: Knudsen number 0.05 to 20, 2 to 60 cells, 30 to 8,000 particles per cell,
3 to 40 neighbours, time step, wall speed 0 to 0.3 and wall temperatures 270 to 330 K. Every fifth is plain DSMC.
Two links are checked for each, every particle after every step:
  original = rules   the real code in edu/ runs and its random numbers are recorded; OldRules.java, the rules written out
                     plainly, gets the same numbers and must give the same positions, velocities, weights and collisions
  rules = fast       OldRules against the fast code, for the engine it would choose and one other
So original = fast up to rounding, for equal random numbers. (It cannot see a bad random generator: test.sh and
run_suite.py do that.) T sets the length: about T seconds of the original code per setting, at least 5 steps.
--starts: every setting gets a start away from equilibrium, a random profile of density, velocity and temperature or two streams, some without flight
and walls. The original has no option for that, so the particles are put into it. --restarts: the fast code is saved, thrown away and read again after every step.
With few particles and few neighbours the weights can grow without limit, a property of the method. The original then stops with
"w is NaN" or goes on with a negative density; the fast code stops. That counts as "diverged", but only if every step before
was the same in both links.
Time steps are kept below 1/5 of a flight across the channel: in longer ones a particle can hit both walls in one step, and
then the two codes share out the weights at the walls differently (fastjava/README.md). Table: runs/fastjava/random/<S>.csv. Exit code 0: nothing failed."""
import argparse, csv, math, os, random, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import replay_old_code as ro

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--count", type=int, default=20); ap.add_argument("--seed", type=int, default=1000)
ap.add_argument("--seconds", type=float, default=5); ap.add_argument("--workers", type=int, default=4)
ap.add_argument("--only", type=int, help="just setting number I, with all output")
ap.add_argument("--starts", action="store_true"); ap.add_argument("--restarts", action="store_true")
a = ap.parse_args()
out = ro.ROOT / "runs/fastjava/random"
classes = ro.build_probe(out)
MFP = 1.0 / (math.sqrt(2.0) * math.pi * 4e-10 * 4e-10 * 1.4e17)        # as Parameters.java computes it


def setting(i):
    r = random.Random(a.seed + i)
    log = lambda lo, hi: math.exp(r.uniform(math.log(lo), math.log(hi)))
    kn, cells, pk = float(f"{log(0.05, 20):.3g}"), r.randint(2, 60), round(log(30, 8000))
    if cells * pk > 150000:
        cells = max(2, 150000 // pk)
    # The original computes the height as (1/Kn) x mean free path, the rules as mean free path / Kn. If the two differ in the
    # last bit, a slow particle leaving a wall amplifies that to 1e-9 cells: move Kn by a few last bits until they agree.
    while MFP / kn != (1.0 / kn) * MFP:
        kn = math.nextafter(kn, 100)
    nb = r.randint(3, max(3, min(40, pk // 5)))
    # at most 0.5 mean collision times, and a flight of at most 1.5 cells in a step at the most probable speed
    dt = float(f"{min(0.5, 1.5 * 1.12838 / (kn * cells), 0.2 * 1.12838 / kn) * log(0.1, 1):.3g}")
    wall, dT = r.choice([0.0, round(r.uniform(0, 0.3), 3)]), r.choice([0.0, round(r.uniform(-30, 30), 1)])
    p = {"knudsen": kn, "cells": cells, "particles_per_cell": pk, "neighbours_per_kernel": nb, "time_step_over_mean_collision_time": dt,
         "wall_speed_over_most_probable_speed": wall, "wall_temperature_top_K": 300.0 + dT, "wall_temperature_bottom_K": 300.0 - dT,
         "reference_temperature_K": 300.0, "reference_number_density_per_m3": 1.4e17, "molecular_mass_kg": 5e-26, "molecular_diameter_m": 4e-10,
         "total_steps": 1000, "transient_snapshots": 1, "steady_sampling_starts_at_step": 0}
    if a.starts:
        s = random.Random(f"start {a.seed + i}")                         # another stream: the settings stay what they are without --starts
        f = [s.uniform(0, 1) for _ in range(6)]
        wave = lambda mean, size, f: [round(mean + size * math.sin(2 * math.pi * (f + (k + 0.5) / cells * (1 + int(3 * f)) / 2)), 4) for k in range(cells)]
        kind = s.choice(["profile", "profile", "streams", "uniform gas"])
        p["initial_state"] = {"density_over_mean": wave(1, 0.4 * f[0], f[1]), "temperature_K": wave(300, 90 * f[2], f[3]),
                              "velocity_x_over_most_probable_speed": wave(0, 0.2, f[4]), "velocity_y_over_most_probable_speed": wave(0, 0.1, f[5])}
        if kind != "profile":
            p["initial_state"] = {"stream_speed_over_most_probable_speed": round(0.05 + 0.25 * f[0], 3)}
        p["homogeneous"] = kind == "uniform gas"
    plain = i % 5 == 4
    engine = ["plain"] if plain else [None, r.random()]                 # its own choice, and one of the two others
    collisions = 0.5 * dt * cells * pk
    cost = 1e-6 * cells * pk + (0 if plain else collisions * 2 * pk * 2e-9)           # seconds per step, roughly
    return {"name": f"random_{a.seed + i}", "kind": "steady", "parameters": p}, plain, engine, max(5, min(5000, int(a.seconds / cost)))


def one(i):
    c, plain, engines, steps = setting(i)
    p, file = c["parameters"], out / c["name"]
    row = {"setting": a.seed + i, "mode": "plain" if plain else "vr", "kn": p["knudsen"], "cells": p["cells"], "particles_per_cell": p["particles_per_cell"],
           "neighbours": p["neighbours_per_kernel"], "dt": p["time_step_over_mean_collision_time"], "wall_speed": p["wall_speed_over_most_probable_speed"],
           "dT": p["wall_temperature_top_K"] - 300, "steps": steps, "result": "same"}
    r = ro.replay(classes, c, file, steps, 4711 + a.seed + i, plain)
    text = r.stdout + r.stderr
    if a.only is not None:
        print(r.stdout, ro.last_words(r))
    m = re.findall(r"(\d+) collisions, .*velocity (\S+), position (\S+), weight (\S+), MX and carry-over (\S+)", r.stdout)
    if m:
        row.update(zip(("collisions", "original_velocity", "original_position", "original_weight", "original_mx"), m[-1]))
    if r.returncode == 5 and "old code stopped" in r.stdout:
        w = re.search(r"stopped in step (\d+)\..*velocity (\S+), position (\S+), weight (\S+), MX and carry-over (\S+)", r.stdout)
        row.update(zip(("original_stopped_in_step", "original_velocity", "original_position", "original_weight", "original_mx"), w.groups()))
    if r.returncode:
        (out / f"{c['name']}.log").write_text(text)
    if r.returncode not in (0, 5):                                      # 5: the original stopped with "w is NaN", the same until then
        row["result"] = "FAILED: original and rules"
        return row
    if r.returncode == 5:
        row["result"] = "diverged"
    used = None
    for engine in engines:
        if isinstance(engine, float):
            engine = [e for e in ("scan", "ordered", "grid") if e != used.group(1)][int(2 * engine)]
        q = subprocess.run([str(ro.HERE / "test.sh"), "long", str(file) + ".json", str(steps)] + ([engine] if engine else []), capture_output=True, text=True,
                           env={**os.environ, "FASTVR_JAVA_OPTS": f"-Dfastvr.restarting={str(a.restarts).lower()}"})
        if a.only is not None:
            print(q.stdout, q.stderr)
        used = re.search(r"^\s+(scan|ordered|grid|plain), ", q.stdout, re.M)
        row["engines"] = (row.get("engines", "") + " " + (used.group(1) if used else str(engine))).strip()
        for key, what in (("fast_velocity", "velocities"), ("fast_weight", "weights"), ("fast_output", "output formulas")):
            w = re.search(what + r"\s+worst (\S+)", q.stdout)
            if w:
                row[key] = max(row.get(key, "0"), w.group(1), key=float)
        if q.returncode == 5:
            row["result"] = "diverged, fast code (" + (used.group(1) if used else str(engine or "its choice")) + ")"
            (out / f"{c['name']}.log").write_text(q.stdout + q.stderr)
            break
        if q.returncode:
            row["result"] = "FAILED: rules and fast code (" + (used.group(1) if used else str(engine)) + ")"
            (out / f"{c['name']}.log").write_text(q.stdout + q.stderr)
            break
    return row


numbers = range(a.count) if a.only is None else [a.only]
rows = []
with ThreadPoolExecutor(a.workers) as ex:
    for row in ex.map(one, numbers):
        rows.append(row)
        print(f"{row['setting']} {row['mode']:5s} Kn {row['kn']:<6.3g} {row['cells']:2d} x {row['particles_per_cell']:<4d} nb {row['neighbours']:<2d} dt {row['dt']:<8} wall {row['wall_speed']:<5} dT {row['dT']:<6.1f}"
              f" {row['steps']:5d} steps {row.get('collisions', '-'):>8s} coll. {row.get('engines', ''):13s} {row['result']}", flush=True)
keys = list(dict.fromkeys(k for r in rows for k in r))
if a.only is None:
    with open(out / f"{a.seed}{'_starts' * a.starts}{'_restarts' * a.restarts}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, keys); w.writeheader(); w.writerows(rows)
n = lambda s: sum(r["result"].startswith(s) for r in rows)
worst = lambda k: max((float(r[k]) for r in rows if k in r), default=0)
print(f"\n{len(rows)} settings: {n('same')} the same, {n('diverged')} diverged, {n('FAILED')} FAILED; "
      f"{sum(int(r.get('collisions', 0)) for r in rows):,} collisions compared")
print(f"largest differences, up to the last step before a divergence: original and rules: velocity {worst('original_velocity'):.0e}, weight {worst('original_weight'):.0e}; "
      f"rules and fast code: velocity {worst('fast_velocity'):.0e}, weight {worst('fast_weight'):.0e}")
sys.exit(1 if n("FAILED") else 0)
