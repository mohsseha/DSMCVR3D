#!/usr/bin/env python3
"""Speed of a VRDSMC code on a quiet machine: one process alone, and 8 at once.

Per case, variance-reduced and plain, it reports
  - nanoseconds per particle per step of one process (wall clock, inside the process), and
  - particle-steps per second of the whole machine,
each as the median, minimum and maximum over the repeats. JVM start-up and
warm-up are excluded; with several processes only the time window in which all
of them were measuring counts.

    python3 fastjava/profiling/benchmark_baseline.py                 # full baseline of the old code
    python3 fastjava/profiling/benchmark_baseline.py --quick         # short check that the script works
    python3 fastjava/profiling/benchmark_baseline.py --label new --command "java -cp build NewCode {case_json} {mode} {seed} {warm} {block} {seconds}"

Protocol for the code under test. It is started in an empty folder holding
input.txt (the old format), runs {warm} steps unmeasured, then keeps printing, for at
least {seconds} seconds, one line per block of about {block} steps:
    BLOCK <start, epoch ns> <end, epoch ns> <steps> <particle steps> <thread CPU ns>
Placeholders: {classes} (old code), {case_json}, {mode} (vr or dsmc), {seed}, {warm}, {block}, {seconds}.
A code that runs several replicas in one process prints the lines of all of them; use --procs 1 for it.
Raw results: runs/profiling/bench/<label>_<time>.json"""
import argparse, json, re, statistics as st, subprocess, sys, time
import build
import run_profile as rp

OLD = ("java -Xmx600m -XX:+UseSerialGC -cp {classes} edu.mit.husain.DSMCVR3D.BenchDriver {warm} {block} {seconds}s")
# steps of warm-up and per block. The warm-up is in steps, so that every code is measured in the same
# physical state: the collision-rate bound MX, and with it the candidate count, grows during a run.
STEPS = {"kn10": (600, 10), "kn1": (10000, 200), "kn0.1": (200, 5), "transient": (19, 1)}


def idle_percent():
    out = subprocess.run(["top", "-l", "2", "-s", "2", "-n", "0"], capture_output=True, text=True).stdout
    return float(re.findall(r"([\d.]+)% idle", out)[-1])


def one(a, case, mode, procs, rep, classes):
    warm, block = STEPS[case]
    warm = max(1, round(warm * a.warm_scale))
    ps = []
    for i in range(procs):
        seed = 800000 + 1000 * rep + i
        work = build.OUT / "bench_work" / f"{a.label}_{case}_{mode}_{i}"
        rp.write_input(case, mode, work, seed)
        cmd = a.command.format(classes=classes, case_json=build.ROOT / "references" / rp.CASES[case][0] / "case.json",
                               mode=mode, seed=seed, warm=warm, block=block, seconds=a.seconds)
        ps.append(subprocess.Popen(cmd.split(), cwd=work, stdout=subprocess.PIPE, stderr=open(work / "stderr.txt", "w"), text=True))
    blocks = []
    for p in ps:
        out = p.communicate()[0]
        if p.returncode:
            raise SystemExit(f"{case} {mode}: exit code {p.returncode}, see {build.OUT}/bench_work")
        b = [tuple(map(int, l.split()[1:6])) for l in out.splitlines() if l.startswith("BLOCK ")]
        t0 = b[0][0] + a.discard * 1e9                     # let the JIT settle on the measuring loop
        blocks.append([x for x in b if x[0] >= t0] or b[-1:])
    lo, hi = max(b[0][0] for b in blocks), min(b[-1][1] for b in blocks)
    if hi <= lo:
        raise SystemExit(f"{case} {mode}: the processes never measured at the same time; raise --seconds")
    work = [sum(x[3] * max(0, min(hi, x[1]) - max(lo, x[0])) / (x[1] - x[0]) for x in b) for b in blocks]
    cpu = sum(x[4] for b in blocks for x in b) / sum(x[3] for b in blocks for x in b)
    return {"case": case, "mode": mode, "procs": procs, "repeat": rep, "window_s": (hi - lo) / 1e9,
            "ns_per_particle_step": st.mean((hi - lo) / w for w in work), "cpu_ns_per_particle_step": cpu,
            "machine_particle_steps_per_s": sum(work) / ((hi - lo) / 1e9)}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--command", default=OLD); ap.add_argument("--label", default="old")
    ap.add_argument("--cases", nargs="+", default=list(STEPS), choices=list(STEPS))
    ap.add_argument("--modes", nargs="+", default=["vr", "dsmc"], choices=["vr", "dsmc"])
    ap.add_argument("--procs", nargs="+", type=int, default=[1, 8]); ap.add_argument("--repeats", type=int, default=5)
    ap.add_argument("--seconds", type=int, default=30, help="measuring time per process")
    ap.add_argument("--discard", type=float, default=2, help="seconds dropped at the start of the measuring time")
    ap.add_argument("--warm-scale", type=float, default=1, help="multiplies the warm-up steps; use the same value for codes to be compared")
    ap.add_argument("--quick", action="store_true", help="1 repeat, 6 s, short warm-up: a test of the script, not a measurement")
    ap.add_argument("--allow-busy", action="store_true", help="run although the machine is not idle (result is marked)")
    a = ap.parse_args()
    if a.quick:
        a.repeats, a.seconds, a.discard, a.warm_scale = 1, 6, 1, 0.05
    idle = idle_percent()
    if idle < 90 and not a.allow_busy:
        raise SystemExit(f"machine is only {idle:.0f}% idle; stop other work or pass --allow-busy")
    classes = build.build()[0]
    res = []
    print(f"{'BUSY MACHINE, not a baseline. ' if idle < 90 else ''}{idle:.0f}% idle at start. Median [min, max] over {a.repeats} repeats.")
    print(f"{'case':10} {'mode':5} {'procs':>5}  {'ns/particle/step, one process':32} {'CPU ns':>7}  machine, million particle-steps/s", flush=True)
    for case in a.cases:
        for mode in a.modes:
            for procs in a.procs:
                r = [one(a, case, mode, procs, k, classes) for k in range(a.repeats)]
                res += r
                f = lambda k, s=1: (lambda v: f"{st.median(v):.1f} [{min(v):.1f}, {max(v):.1f}]")([x[k] * s for x in r])
                print(f"{case:10} {mode:5} {procs:5}  {f('ns_per_particle_step'):32} {st.median(x['cpu_ns_per_particle_step'] for x in r):7.1f}  "
                      f"{f('machine_particle_steps_per_s', 1e-6)}   (window {min(x['window_s'] for x in r):.0f} s)", flush=True)
    d = build.OUT / "bench"; d.mkdir(parents=True, exist_ok=True)
    f = d / f"{a.label}_{time.strftime('%Y%m%d_%H%M%S')}.json"
    java = subprocess.run(["java", "-version"], capture_output=True, text=True).stderr.splitlines()[0]
    f.write_text(json.dumps({"label": a.label, "command": a.command, "idle_percent_at_start": idle, "java": java,
                             "settings": {k: getattr(a, k) for k in ("repeats", "seconds", "discard", "warm_scale")}, "results": res}, indent=1))
    print("raw:", f)


if __name__ == "__main__":
    main()
