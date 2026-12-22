# Reference results: where they came from and why

Built by `tools/validation/make_references.py` on 2026-12-20. Each case folder
holds three result sets in the same format (SI units, one row per snapshot
and cell).

| File | What it is | Used for |
|---|---|---|
| `final_code.csv` | Final Java VRDSMC code, mean of independent replicas, one standard error per value | Same-algorithm mode: ports and optimisations must match it within 1% of signal |
| `dsmc.csv` | Archived PhD plain DSMC run of the same flow | Physics mode: how far a method is from the true solution |
| `thesis_archive.csv` | Archived PhD VRDSMC result behind the thesis figures | Record only |

## Why the final code is the reference, and not the thesis archive

The archived VRDSMC results were produced by older versions of the code; each
archive folder keeps the source that produced it. Re-running that older source
reproduces its archive within noise in every case tested, but the final code
(`DSMCVR3D` commit `a08d871`, start-up banner "Ver 20") gives results that
differ by more than 1%. A new code can only be a port of one algorithm, so the
reference is the final code, run fresh.

Code differences found in the archived versions:

- Kn 1 steady and the tier 3 transient: no per-cell conservation of the weight
  sum after collisions, and an older rule for resetting weights at the walls.
- Kn 0.1 steady and Kn 10 steady: an extra damping step on the collision-rate
  bound, and a small difference in the wall branch.

## Provenance

| Case | `final_code.csv` | `thesis_archive.csv` folder | `dsmc.csv` folder |
|---|---|---|---|
| tier1_kn10_couette_heating | 96 replicas × 100,000 steps, seeds 400000–400095 | `10.-10-1-0.15-3000-10` | `DSMC-10.-10-1-0.15-3000-10` |
| tier2_kn1_couette | 144 replicas × 300,000 steps, seeds 300000–300143 | `FINAL-Kn1.0-24cell-100-S10` | `DSMC-1.0-24-1.0-0.085-1000-10` (1,000 particles per cell, not 100) |
| tier2_kn0.1_couette_heating | 96 replicas × 20,000 steps, seeds 200000–200095 | `0.1-20-1-0.15-3000-10` | `DSMC-0.1-20-1-0.15-3000-10` |
| tier3_kn0.1_transient_temperature_step | 600 replicas × 10 ensembles, seeds 100000–100599 | `Final-kn0.1-7500-10-60cell-DT-Trans` | `DSMC-Reference-kn0.1-DT-7500-60-Trans` |

Archive folders are under `phd_runs/Research.Notes.And.Documents/Results/`
(not in the repository); `case.json` holds a checksum of each original file.
The final-code replicas were produced by `tools/validation/run_java_check.py`
and are reproducible from the seeds; the raw replica files are in `runs/`
(not in the repository).

One correction applies to everything read from the Java code: velocity was
formed with an integer division that made it too small by up to
1/(particles per cell). Exact division is used here.

The neighbour-search grid setting `defPkVCell` was 6 in some archived runs and
10 in the fresh ones. It was tested and does not change the results.

## Measured distances (worst cell, % of signal)

Signal is the largest departure from equilibrium in the case. Density and
cross-flow velocity are omitted where their signal is too weak to resolve.

Final code against the thesis archive:

| Case | Velocity | Temperature | Heat flux |
|---|---|---|---|
| Tier 1, Kn 10 steady | 0.05 | 0.13 | 0.29 |
| Tier 2, Kn 1 steady | 4.2 | 6.5 | 7.7 |
| Tier 2, Kn 0.1 steady | 0.10 | 2.7 | 3.0 |
| Tier 3, transient | 1.6 (vertical) | 0.44 | 0.75 |

Final code against plain DSMC (the bias of the method in each case):

| Case | Velocity | Temperature | Heat flux |
|---|---|---|---|
| Tier 1, Kn 10 steady | 0.25 | 0.41 | 0.62 |
| Tier 2, Kn 1 steady | 1.6 | 8.0 | 3.6 |
| Tier 2, Kn 0.1 steady | 0.59 | 3.9 | 2.8 |
| Tier 3, transient | 1.7 (vertical) | 0.41 | 0.89 |

Tier 3 density differs from DSMC by 1.5% and from the archive by 0.5%.

## Known weaknesses of the reference

- Tier 2 runs use few particles per cell, so the variance-reduced answer is
  several percent from DSMC there. This is expected of the method and makes
  those cases sensitive tests of a port.
- In tier 3 the final code is further from DSMC on vertical velocity than the
  older code was (1.7% against 1.2%). The cause is not yet known.
- `dsmc.csv` and `thesis_archive.csv` carry no error bars.
