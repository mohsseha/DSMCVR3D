#!/usr/bin/env python3
"""Build references/<case>/ in the neutral format. Three reference sets per case:

  final_code.csv      variance-reduced results of the final Java code, averaged over
                      independent replicas in runs/java_check/, with an error bar per value
  thesis_archive.csv  the archived PhD variance-reduced result (older code versions)
  dsmc.csv            the archived PhD plain DSMC result for the same flow

Usage:  python3 tools/validation/make_references.py
Needs a JDK on the PATH (the old files are Java-serialized objects), phd_runs/ and runs/java_check/."""
import csv, gzip, hashlib, json, math, shutil, subprocess, tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ARCHIVE = ROOT / "phd_runs/Research.Notes.And.Documents/Results"
OUT = ROOT / "references"
HERE = Path(__file__).resolve().parent

RUNS = ROOT / "runs/java_check"
QUANT = ["density", "velocity_x", "velocity_y", "temperature", "heat_flux_y"]

# name, tier, archive folder, kind, one-line description, archived plain DSMC folder
CASES = [
    ("tier1_kn10_couette_heating", 1, "10.-10-1-0.15-3000-10", "steady",
     "Steady Couette heating, Kn 10", "DSMC-10.-10-1-0.15-3000-10"),
    ("tier2_kn1_couette", 2, "FINAL-Kn1.0-24cell-100-S10", "steady",
     "Steady Couette, Kn 1", "DSMC-1.0-24-1.0-0.085-1000-10"),
    ("tier2_kn0.1_couette_heating", 2, "0.1-20-1-0.15-3000-10", "steady",
     "Steady Couette heating, Kn 0.1", "DSMC-0.1-20-1-0.15-3000-10"),
    ("tier3_kn0.1_transient_temperature_step", 3, "Final-kn0.1-7500-10-60cell-DT-Trans", "transient",
     "Transient wall-temperature step, Kn 0.1", "DSMC-Reference-kn0.1-DT-7500-60-Trans"),
]
FINAL_CODE = {"repository": "DSMCVR3D", "commit": "a08d871", "banner_version": 20}
# column order printed by ExtractResult (variance-reduced estimates first)
COLS = ["density", "velocity_x", "velocity_y", "temperature", "heat_flux_y",
        "plain_density", "plain_velocity_x", "plain_velocity_y", "plain_temperature",
        "plain_heat_flux_y", "weight_variance", "samples"]
KEEP = ["density", "velocity_x", "velocity_y", "temperature", "heat_flux_y", "weight_variance", "samples"]


BUG = "(Eq.Nsamples/Eq.Nsteps)"          # long / long: drops the fractional part
FIX = "((double)Eq.Nsamples/Eq.Nsteps)"


def patched_classes(folder: Path, tmp: Path) -> Path:
    """Recompile the run's own source with the velocity integer division fixed.

    The PhD code computes the velocities with an integer division of two long
    counters, which makes them too small by up to 1/(particles per cell).
    Fields and serialVersionUIDs are untouched, so the old file still loads."""
    src, out = tmp / "src", tmp / "classes"
    shutil.copytree(folder / "edu", src / "edu", ignore=shutil.ignore_patterns("*.class"))
    cell = next(src.rglob("Cell.java"))
    text = cell.read_text(errors="replace")
    if BUG not in text:
        raise SystemExit(f"{folder.name}: expected integer division not found in Cell.java")
    cell.write_text(text.replace(BUG, FIX))
    subprocess.run(["javac", "-nowarn", "-encoding", "ISO-8859-1", "-d", str(out)]
                   + [str(f) for f in src.rglob("*.java")], check=True, capture_output=True)
    return out


def extract(folder: Path, classes: Path):
    res = folder / "output.result"
    with tempfile.TemporaryDirectory() as t:
        run_classes = patched_classes(folder, Path(t))
        out = subprocess.run(["java", "-cp", f"{classes}:{run_classes}", "ExtractResult", str(res)],
                             check=True, capture_output=True, text=True).stdout
    params, rows = {}, []
    for line in out.splitlines():
        f = line.split()
        if not f or f[0] == "#":
            continue
        if f[0] == "P":
            params[f[1]] = " ".join(f[2:])
        else:
            rows.append((f[0], int(f[1]), dict(zip(COLS, f[2:]))))
    return params, rows, hashlib.sha256(res.read_bytes()).hexdigest()


def write_rows(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)
    return len(rows)


def final_code_rows(name, kind, ncell, nsnap, folder=None):
    """Mean and standard error over independent replicas (default: the final code's)."""
    files = sorted(Path(folder or RUNS / name).glob("*.txt.gz"))
    n, s1, s2, samples, seeds = 0, {}, {}, {}, []
    for f in files:
        with gzip.open(f, "rt") as fh:
            for line in fh:
                p = line.split()
                if not p or p[0] == "P":
                    continue
                if p[0] == "#":
                    if len(p) > 2 and p[1] == "seed":
                        seeds.append(int(p[2]))
                    continue
                if (kind == "steady") != (p[0] == "SS"):
                    continue
                key = ("steady" if kind == "steady" else int(p[0][1:]), int(p[1]))
                if key[0] != "steady" and key[0] >= nsnap:
                    continue
                v = [float(x) for x in p[2:7]]
                a, b = s1.setdefault(key, [0.0] * 5), s2.setdefault(key, [0.0] * 5)
                for j in range(5):
                    a[j] += v[j]; b[j] += v[j] * v[j]
                samples[key] = samples.get(key, 0.0) + float(p[-1])
        n += 1
    rows = []
    for key in sorted(s1, key=lambda k: (0 if k[0] == "steady" else k[0], k[1])):
        row = [key[0], key[1], f"{(key[1] + 0.5) / ncell:.6f}"]
        for j in range(5):
            mean = s1[key][j] / n
            var = max(s2[key][j] / n - mean * mean, 0.0) * n / (n - 1)
            row += [repr(mean), repr(math.sqrt(var / n))]
        rows.append(row + [int(samples[key])])
    return rows, n, (min(seeds), max(seeds))


def main():
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run(["javac", "-d", tmp, str(HERE / "ExtractResult.java")], check=True)
        for name, tier, src, kind, desc, dsmc_src in CASES:
            p, rows, sha = extract(ARCHIVE / src, Path(tmp))
            dp, drows, dsha = extract(ARCHIVE / dsmc_src, Path(tmp))
            g = lambda k: float(p[k])
            ncell = int(p["celly"])
            mean_collision_time = g("mfpRef") / g("CbarRef")
            case = {
                "name": name, "tier": tier, "kind": kind, "description": desc,
                "parameters": {
                    "knudsen": g("mfpRef") / g("Ly"),
                    "cells": ncell,
                    "particles_per_cell": int(p["pkPerCell"]),
                    "neighbours_per_kernel": int(p["PKS_EPS"]),
                    "time_step_over_mean_collision_time": g("dt") / mean_collision_time,
                    "wall_speed_over_most_probable_speed": g("wallSpeed") / g("mpvRef"),
                    "wall_temperature_top_K": g("TWallTop"),
                    "wall_temperature_bottom_K": g("TWallBottom"),
                    "reference_temperature_K": g("TRef"),
                    "reference_number_density_per_m3": g("n0Ref"),
                    "molecular_mass_kg": g("mass"),
                    "molecular_diameter_m": g("dia"),
                    "total_steps": int(p["totalSteps"]),
                    "transient_snapshots": int(p["endTransSampling"]),
                    "steady_sampling_starts_at_step": int(p["startSSSampling"]),
                },
                "derived": {
                    "mean_free_path_m": g("mfpRef"),
                    "most_probable_speed_m_per_s": g("mpvRef"),
                    "mean_collision_time_s": mean_collision_time,
                    "domain_height_m": g("Ly"),
                },
                "units": "SI: density 1/m^3, velocity m/s, temperature K, heat flux W/m^2",
                "columns": {
                    "snapshot": "time step index (0-based) for transient cases; 'steady' for the steady-state average",
                    "cell": "cell index from the bottom wall, 0-based",
                    "y_over_height": "cell centre, as a fraction of the wall spacing",
                    "samples": "number of samples accumulated in this row (ensembles for a snapshot, steps for steady)",
                },
                "source": {"archive_folder": src, "file": "output.result", "sha256": sha,
                           "code_under_which_it_ran": f"{src}/edu (saved beside the result)"},
                "corrections": ["Velocities recomputed with exact division. The PhD code divides two "
                                "integer counters when forming velocity, making it too small by up to "
                                "1/(particles per cell); temperature and heat flux use velocity and "
                                "shift slightly too."],
            }
            nsnap = int(p["endTransSampling"])
            want = (lambda tag: tag != "SS" and int(tag[1:]) < nsnap) if kind == "transient" else (lambda tag: tag == "SS")
            d = OUT / name
            d.mkdir(parents=True, exist_ok=True)
            head = ["snapshot", "cell", "y_over_height"]
            snap = lambda tag: "steady" if tag == "SS" else tag[1:]
            ypos = lambda cell: f"{(cell + 0.5) / ncell:.6f}"
            n_arch = write_rows(d / "thesis_archive.csv", head + KEEP,
                                [[snap(t), c, ypos(c)] + [v[k] for k in KEEP] for t, c, v in rows if want(t)])
            n_dsmc = write_rows(d / "dsmc.csv", head + QUANT + ["samples"],
                                [[snap(t), c, ypos(c)] + [v["plain_" + k] for k in QUANT] + [v["samples"]]
                                 for t, c, v in drows if want(t)])
            frows, nrep, seeds = final_code_rows(name, kind, ncell, nsnap)
            n_final = write_rows(d / "final_code.csv",
                                 head + [x for q in QUANT for x in (q, q + "_err")] + ["samples"], frows)
            (d / "profiles.csv").unlink(missing_ok=True)
            case["columns"]["<quantity>_err"] = "one standard error of the value beside it (final_code.csv only)"
            case["reference_sets"] = {
                "final_code": {
                    "file": "final_code.csv", "method": "variance-reduced DSMC",
                    "use": "same-algorithm mode: a port or optimisation must match this within 1% of signal",
                    "code": dict(FINAL_CODE, correction="velocity integer division fixed, as below"),
                    "replicas": nrep, "seeds": f"{seeds[0]} to {seeds[1]}",
                    "produced_by": "tools/validation/run_java_check.py",
                    "error_bars": "standard error over independent replicas",
                },
                "thesis_archive": {
                    "file": "thesis_archive.csv", "method": "variance-reduced DSMC, older code version",
                    "use": "record of the published results; not used for pass or fail",
                    "source": case["source"], "error_bars": "not stored in the archive",
                },
                "dsmc": {
                    "file": "dsmc.csv", "method": "plain DSMC",
                    "use": "physics mode: measures how far a method is from the true solution",
                    "source": {"archive_folder": dsmc_src, "file": "output.result", "sha256": dsha},
                    "particles_per_cell": int(dp["pkPerCell"]), "error_bars": "not stored in the archive",
                },
            }
            tmpf = d / "case.json.tmp"
            tmpf.write_text(json.dumps(case, indent=2) + "\n")
            tmpf.rename(d / "case.json")
            print(f"{name}: final_code {n_final} rows from {nrep} replicas, thesis_archive {n_arch}, dsmc {n_dsmc}")


if __name__ == "__main__":
    main()
