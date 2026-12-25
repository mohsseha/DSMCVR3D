#!/usr/bin/env python3
"""Saving and continuing, tested on the program itself (test.sh does it inside, step by step). About 7 minutes.

  check_restart.py [--short]      --short leaves out the test of the clock, which has to wait for a minute

1. Runs that are killed (kill -9) at random moments and continued, also with another number of threads, must give the same files as runs
   that are left alone, byte by byte: the four reference cases, variance-reduced and plain, double and single precision, and a start away from equilibrium.
2. A run that starts from the particles that another one has kept, both also interrupted.
3. The clock: --save-every 1 saves after a minute, and once more after the next.
4. What must be refused: damaged saves, a save of a run with other settings, wrong options.
5. A run that ends because weights ran away keeps what is finished.
Exit code 0: all as it should be."""
import argparse, itertools, json, os, shutil, subprocess, sys, tempfile, time
from pathlib import Path
from interrupted import RUN, interrupted

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--short", action="store_true")
a = ap.parse_args()
ROOT = RUN.parents[1]
tmp = Path(tempfile.mkdtemp())
bad = 0


def say(ok, what):
    global bad
    bad += not ok
    print(("ok    " if ok else "FAIL  ") + what, flush=True)


def run(args, **env):
    return subprocess.run([str(RUN)] + [str(x) for x in args], capture_output=True, text=True, env={**os.environ, **env})


def same(x, y):
    return x.exists() and y.exists() and x.read_bytes() == y.read_bytes()


# ---------------------------------------------------------------- 1
ref = {n: ROOT / f"references/{d}/case.json" for n, d in (("Kn 1", "tier2_kn1_couette"), ("Kn 10", "tier1_kn10_couette_heating"),
                                                          ("Kn 0.1", "tier2_kn0.1_couette_heating"), ("transient", "tier3_kn0.1_transient_temperature_step"))}
for n in ("Kn 10", "Kn 0.1"):                                                  # without the long way to the steady state
    c = json.loads(ref[n].read_text()); c["parameters"]["steady_sampling_starts_at_step"] = 100
    ref[n] = tmp / (n.replace(" ", "") + ".json"); ref[n].write_text(json.dumps(c))
c = json.loads(ref["Kn 1"].read_text())
k = c["parameters"]["cells"]
c["parameters"]["initial_state"] = {"density_over_mean": [1 + 0.2 * (-1) ** (i // 4) for i in range(k)], "temperature_K": [280 + 40 * i / k for i in range(k)], "velocity_x_over_most_probable_speed": 0.05}
ref["profile"] = tmp / "profile.json"; ref["profile"].write_text(json.dumps(c))
size = {"Kn 1": (12, 25000), "Kn 10": (12, 3000), "Kn 0.1": (12, 100), "transient": (12, 1), "profile": (12, 25000)}
total = went_on = 0
for i, (case, mode, precision) in enumerate(itertools.product(ref, ("vr", "dsmc"), ("double", "single"))):
    replicas, samples = size[case]
    args = ["--mode", mode, "--precision", precision, ref[case], "--seed", 100 + i, "--replicas", replicas, "--samples", samples * (3 if mode == "dsmc" else 1)]
    w = run(args + [tmp / "w.csv", "--each", tmp / "w.each"])
    code, kills, middle, text = interrupted([str(x) for x in args + [tmp / "c.csv", "--each", tmp / "c.each"]], seed=i, kills=4)
    total += kills; went_on += middle
    say(w.returncode == code == 0 and middle > 0 and same(tmp / "w.csv", tmp / "c.csv") and same(tmp / "w.each", tmp / "c.each") and not (tmp / "c.csv.saved").exists(),
        f"{case}, {mode}, {precision}: killed {kills} times, {middle} replicas continued in the middle" + ("" if code == 0 else "\n" + text[-800:]))
    for f in tmp.glob("[wc].*"): f.unlink()
print(f"      {total} kills in all, {went_on} replicas continued in the middle")

# ---------------------------------------------------------------- 2
for mode in ("vr", "dsmc"):
    args = ["--mode", mode, ref["Kn 1"], "--replicas", 10, "--samples", 60000]
    run(args + [tmp / "w.csv", "--seed", 7, "--keep-particles", tmp / "w.particles"])
    code, kills, middle, _ = interrupted([str(x) for x in args + [tmp / "c.csv", "--seed", 7, "--keep-particles", tmp / "c.particles"]], seed=50)
    w = run(args + [tmp / "w2.csv", "--seed", 8, "--start-from", tmp / "w.particles"])
    code2, kills2, middle2, _ = interrupted([str(x) for x in args + [tmp / "c2.csv", "--seed", 8, "--start-from", tmp / "c.particles"]], seed=51)
    plain = run(args + [tmp / "p.csv", "--seed", 8])
    say(code == code2 == w.returncode == plain.returncode == 0 and middle > 0 and middle2 > 0 and same(tmp / "w.csv", tmp / "c.csv") and same(tmp / "w2.csv", tmp / "c2.csv")
        and not same(tmp / "p.csv", tmp / "w2.csv"), f"{mode}: a run that keeps its particles, killed {kills} times, and one that starts from them, killed {kills2} times")

# ---------------------------------------------------------------- 4
args = [ref["Kn 1"], tmp / "r.csv", "--seed", 3, "--replicas", 8, "--samples", 300000]
saved = tmp / "r.csv.saved"
p = subprocess.Popen([str(RUN)] + [str(x) for x in args], env={**os.environ, "FASTVR_JAVA_OPTS": "-Dfastvr.saveMillis=300"}, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
while not saved.exists() and p.poll() is None: time.sleep(0.05)
time.sleep(1); p.kill(); p.wait()
good = saved.read_bytes()


def refused(what, words, args):
    r = run(args)
    say(r.returncode == 4 and words in r.stderr and not (tmp / "r.csv").exists(), f"refused: {what}" + ("" if r.returncode == 4 else f" (exit {r.returncode})"))


refused("starting again over a stopped run", "--resume", args)
for what, change in (("seed", ["--seed", 4]), ("number of replicas", ["--replicas", 9]), ("number of samples", ["--samples", 300001]), ("mode", ["--mode", "dsmc"]), ("precision", ["--precision", "single"])):
    refused(f"continuing with another {what}", "other settings", args + ["--resume"] + change)
other = json.loads(ref["Kn 1"].read_text()); other["parameters"]["wall_speed_over_most_probable_speed"] *= 1.0000001
(tmp / "other.json").write_text(json.dumps(other))
refused("continuing with a wall speed that differs in the 7th digit", "wall speed", [tmp / "other.json"] + args[1:] + ["--resume"])
n = len(good)
for what, b in (("cut off", good[:n // 2]), ("without its last byte", good[:-1]), ("empty", b""), ("one bit changed", good[:n // 3] + bytes([good[n // 3] ^ 1]) + good[n // 3 + 1:])):
    saved.write_bytes(b); refused(f"a save, {what}", "damaged", args + ["--resume"])
saved.write_bytes(good)
left = tmp / "r.csv.saved.new"; left.write_bytes(b"half a file")              # as left by a kill while saving
w = run(args[:1] + [tmp / "w.csv"] + args[2:]); r = run(args + ["--resume"])
say(w.returncode == r.returncode == 0 and same(tmp / "w.csv", tmp / "r.csv"), "the good save, beside one that was cut off while it was written: continued")
(tmp / "r.csv").unlink()
refused("nothing to continue", "no saved run", args + ["--resume"])
for x in ("0", "-5", "0.5", "x"): refused(f"--save-every {x}", "minute" if x in ("0", "-5") else "whole number", args + ["--save-every", x])
run(["--mode", "dsmc", ref["Kn 1"], tmp / "x.csv", "--replicas", 8, "--samples", 10, "--keep-particles", tmp / "plain.particles"])
refused("a variance-reduced start from plain DSMC", "no weights", args + ["--start-from", tmp / "plain.particles"])
refused("particles of another flow", "another gas", ["--mode", "dsmc", ref["Kn 10"]] + args[1:] + ["--start-from", tmp / "plain.particles"])
refused("fewer particles than replicas", "holds 8 replicas", ["--mode", "dsmc"] + args + ["--replicas", 9, "--start-from", tmp / "plain.particles"])
warm = json.loads(ref["Kn 1"].read_text()); warm["parameters"]["initial_state"] = {"temperature_K": 310}
(tmp / "both.json").write_text(json.dumps(warm))
refused("particles and an initial state at once", "only one can be the start", ["--mode", "dsmc", tmp / "both.json"] + args[1:] + ["--start-from", tmp / "plain.particles"])
refused("a file that holds no particles", "not a file of particles", args + ["--start-from", ref["Kn 1"]])

# ---------------------------------------------------------------- 5
c = json.loads(ref["Kn 1"].read_text())
c["parameters"].update(knudsen=0.5, cells=8, particles_per_cell=60, neighbours_per_kernel=3, time_step_over_mean_collision_time=0.1, wall_speed_over_most_probable_speed=0.3,
                       wall_temperature_top_K=330.0, wall_temperature_bottom_K=270.0, steady_sampling_starts_at_step=0)
(tmp / "away.json").write_text(json.dumps(c))
args = [tmp / "away.json", tmp / "r.csv", "--seed", 900, "--replicas", 24, "--samples", 300, "--workers", 2]
r1 = run(args); left = saved.exists()
r2 = run(args + ["--resume", "--skip-diverged"])
w = run([args[0], tmp / "w.csv"] + args[2:] + ["--skip-diverged", "--keep-particles", tmp / "gaps.particles"])
say(r1.returncode == 4 and left and "--resume --skip-diverged" in r1.stderr and r2.returncode == w.returncode == 0 and "LEFT OUT" in r2.stdout and "continues: 0" not in r2.stdout
    and same(tmp / "w.csv", tmp / "r.csv"), "a run that diverging weights have ended is saved, and goes on with --skip-diverged")
n = 24 - int(w.stdout.split("diverged: ")[1].split()[0])
(tmp / "r.csv").unlink(missing_ok=True)
args = [tmp / "away.json", tmp / "r.csv", "--seed", 1, "--samples", 5, "--skip-diverged", "--start-from", tmp / "gaps.particles", "--replicas"]
refused(f"{n + 1} replicas from a file that has kept {n} of 24", f"holds {n} replicas", args + [n + 1])
say(run(args + [n]).returncode == 0, f"{n} replicas from it")

# ---------------------------------------------------------------- 3
if not a.short:
    args = [ref["Kn 0.1"], "--seed", 9, "--replicas", 2, "--workers", 2, "--samples", 24000]
    t0 = time.time()
    p = subprocess.Popen([str(RUN)] + [str(x) for x in args + [tmp / "c.csv", "--save-every", 1]], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    alone = subprocess.Popen([str(RUN)] + [str(x) for x in args + [tmp / "w.csv"]], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    f, seen = tmp / "c.csv.saved", []
    while p.poll() is None and len(seen) < 2:
        if f.exists() and (not seen or f.stat().st_mtime > seen[-1]): seen.append(f.stat().st_mtime)
        time.sleep(0.1)
    p.kill(); p.wait()
    times = [x - t0 for x in seen]
    say(len(times) == 2 and 60 <= times[0] < 65 and 120 <= times[1] < 128, "--save-every 1 saved after " + ", ".join(f"{x:.0f}" for x in times) + " seconds, into the same file")
    r = run(args + [tmp / "c.csv", "--resume"])
    say(alone.wait() == r.returncode == 0 and same(tmp / "w.csv", tmp / "c.csv"), "and continued from the second save")
shutil.rmtree(tmp)
print("all as it should be" if not bad else f"{bad} FAILED")
sys.exit(1 if bad else 0)
