# VRDSMC validation harness — spec

**Purpose.** Decide automatically whether a VRDSMC implementation is correct.
Scope is test methodology and tooling only; how new code is built belongs to
a separate spec.

## 1. Two modes, chosen explicitly

| | Same-algorithm mode | Physics mode |
|---|---|---|
| Use for | ports and optimisations that keep the method | changes to the method itself |
| Reference set | `final_code` | `dsmc` |
| Result | pass or fail at 1% of signal | measured distance from DSMC, beside the baseline's |

Every report names the reference it used. The variance-reduced method has a
real bias at finite particle count, so a faithful port must reproduce that
bias; that is why the two modes need different references.

## 2. Reference sets

`references/<case>/` holds `case.json` (parameters, units, provenance) and
three result files in one neutral format. `references/README.md` records
where each came from and how far apart they are.

- `final_code.csv`: the final Java code (`DSMCVR3D` commit `a08d871`, banner
  version 20), averaged over independent replicas, with one standard error
  beside every value.
- `dsmc.csv`: the archived plain DSMC run of the same flow.
- `thesis_archive.csv`: the archived variance-reduced result behind the
  thesis figures. It came from older code versions and differs from the final
  code by up to 7%, so it is a record only, never a pass criterion.

One correction applies to everything read from Java: velocity was formed with
an integer division that made it too small by up to 1/(particles per cell).
The tools use exact division. New code must not copy the truncation.

## 3. Interface for the code under test

    run-case <case.json> <out-file>

- Input: the parameters in `case.json`, plus a seed.
- Output: the format of `final_code.csv`: per snapshot and cell, density,
  velocity x, velocity y, temperature and heat flux y, each with one standard
  error. How the error is obtained (replicas, ensembles, blocks longer than
  the correlation time) is up to the code; particle counts are not valid
  sample counts.

## 4. Verdict in same-algorithm mode

Signal = largest departure from equilibrium over all cells and snapshots.
Error bar = new and reference errors combined.

- **Inconclusive**, never a pass: 3 error bars exceed 1% of the signal.
- **Fail:** a value differs by more than 1% of the signal and by more than
  3 error bars.
- **Pass:** otherwise.
- Quantities whose signal the reference cannot itself resolve to 1% (vertical
  velocity in Couette flow, for example) are reported in error bars and not
  judged at 1%.
- Runtime is not a criterion.

## 5. Tiers (run in order, stop at first failure)

| Tier | Case | Kn | Cells | Particles/cell | What it proves |
|---|---|---|---|---|---|
| 1 Smoke | Steady Couette heating, wall speed 0.15 | 10 | 10 | 3,000 | free flight and wall rules |
| 2 Standard | Steady Couette, wall speed 0.085 | 1 | 24 | 100 | collisions and kernel; few particles, so very sensitive to algorithm details |
| 2 Standard | Steady Couette heating, wall speed 0.15 | 0.1 | 20 | 3,000 | collisions, kernel and moving wall at low Kn |
| 3 Crown jewel | Transient wall-temperature step, 300 → 290/310 K, 90 snapshots | 0.1 | 60 | 7,500 | every moment, resolved in time |

All use 10 neighbours per kernel.

## 6. Tooling (`tools/validation/`)

The harness language is an implementation choice.

- `make_references.py` with `ExtractResult.java`: builds `references/`.
- `run_java_check.py`: runs the old code as independent replicas (made the
  reference).
- `compare.py`: one result against one chosen reference set; verdict or
  distance per quantity. The verdict of section 4 is coded here only.
- `run_suite.py quick|full --code "<command>"`: walks the tiers, stops at the
  first failure, writes `report.txt` and `report.json` under `runs/suite/`.
  Exit code 0 only if all four cases pass. `quick` looks for gross errors and
  normally ends INCONCLUSIVE; `full` has enough samples for a verdict. The
  sample calculation is in `run_suite.py --help`.
- `run_case_java.py`: the old code behind the same interface.
  `run_case_replay.py`: stored replicas behind it.
- `calibrate_suite.py`: measures false alarms, sample needs and detection from
  stored replicas; writes `suite_calibration.json`. `selftest_suite.py`: checks
  the runner on correct, broken and known-different results.
- `new_flows.py`: flows outside the four cases; stored replicas of the old code
  (`new_flows/`) against the code under test, by a test that shuffles the labels.
- Step by step, on the old code's own random numbers: `random_settings.py` and
  `replay_old_code.py`, kept with the code they test. `validate.sh` runs all.

The runner extends the call of section 3 with
`--seed S --replicas R --samples N --workers W`. Replica i uses a random stream
fixed by S + i. N is sampled steps per replica after the sampling start (steady)
or ensembles per replica (transient). The `samples` column must equal R x N.
With `--allow-lost` a code may leave out replicas whose weights ran away (the
column then shows the samples used). Their number is compared with the old code's
at the false-alarm rate of the same-code test; a rejection gives DIFFERENT.
Each case is called twice with different seeds.

**Saving and continuing.** A code that can be stopped and continued must give the same output as if it had
not been stopped, to the last bit. The test kills it at random moments, repeatedly, also while it saves, and
compares files. The runner can be given a command that does this on every call; the verdicts must not change.

**Other starts.** A steady state must not depend on the start: the steady cases must also pass when they start
from the opposite of the flow the walls want. Starts that are resolved in time are compared with plain DSMC.

Beside the verdict of section 4 the runner reports, separately:

- **Exact checks:** rows, cells, snapshots, no NaN, sample count, seed has an
  effect, total mass conserved to 1e-6 (the old code reaches 1e-13; versions
  without weight conservation 1e-5).
- **Same-code test:** differences in error bars, calibrated on random splits of
  the old code's replicas to reject a correct code once in 100 per case. It tells
  a real FAIL from chance and sees shifts too small for the 1% rule. A rejection
  gives the result DIFFERENT, which is not a pass but is kept apart from FAIL.

## 7. Open items

1. The fail rule tolerates no chance exceedances. Measured on the old code
   against itself: a wrong FAIL in under 1% of runs for the steady cases at any
   size, but in about 30% of transient runs with 1,500 ensembles, 8% with 2,000
   and none in 400 trials with 3,000. The rule is unchanged; `full` uses 3,200
   ensembles. To decide: whether that is enough, and whether DIFFERENT with a
   spec PASS should block a change (at present it does).
2. `dsmc.csv` and `thesis_archive.csv` have no error bars. Measuring the DSMC
   noise needs a set of short plain DSMC replicas.
3. The Kn 1 DSMC run used 1,000 particles per cell, the VR runs 100.
4. In tier 3 the final code is further from DSMC than the older code on
   vertical velocity (1.7% against 1.2%, worst cell). Cause not yet known.
5. Optional later: the archived high-resolution run (50 cells, 30,000
   particles per cell).
