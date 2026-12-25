# Version 21: fast VRDSMC and plain DSMC

Same collision rules, walls, neighbour ball and weight correction as version 20 (the original in `../edu/`), new data layout and
algorithms. Given the same random numbers it does the same collisions, step by step, to rounding (LOG.md 24, 30). On an M1, quiet,
double precision, in nanoseconds per particle and step:

| | Kn 10 | Kn 1 | Kn 0.1 | transient |
|---|---|---|---|---|
| variance-reduced, one core | 10.0 | 10.2 | 89 | 34 |
| plain DSMC, one core | 4.0 | 4.3 | 9.7 | 6.1 |
| variance-reduced, 8 threads (whole machine) | 2.7 | 2.8 | 26 | 10.8 |
| plain DSMC, 8 threads | 1.1 | 1.1 | 3.0 | 2.4 |
| old code, variance-reduced, one core | 476 | 491 | 1192 | 669 |
| old code, variance-reduced, 8 programs | 110 | 112 | 275 | 192 |

Full comparison, conditions and open points: RESULTS.md.

## Use

    ./build.sh                 compile into build/ (needs only a JDK; written with OpenJDK 23)
    ./test.sh                  deterministic tests against the rules of the old code, about 20 s
    ./run-case [--mode vr|dsmc] [--precision double|single] <case.json> <out.csv> --seed S --replicas R --samples N [--workers W] [--each FILE] [--moments FILE] [--skip-diverged]
               [--save-every MINUTES] [--resume] [--keep-particles FILE] [--start-from FILE]

- `--mode dsmc` is plain DSMC without weights. `--precision single` is an approximation, off by default, 0 to 40% faster. It passes the
  full level in all four cases (LOG.md 27, 28).
- Input and output are those of `specs/validation-spec.md` section 3. Steady: N sampled steps per replica after
  `steady_sampling_starts_at_step`. Transient: N ensembles per replica. Error bars come from the scatter of the replicas.
- Replica i uses the random stream of seed S+i; the result does not depend on W (tested).
- `--each FILE` also writes the result of every single replica.
- `--moments FILE` writes two more quantities: the temperature of the motion across the channel alone, and the xy element of the pressure tensor.
- `--skip-diverged`: a replica whose weights diverge is left out and counted, instead of ending the run. Then look at the count: if more than
  a few are lost, the averages are over a selection.
- Refused at the start: time steps in which the most probable speed covers more than 2.7 cell heights, fewer than 20 particles per
  cell (as in the original), more than about 14 million particles in a replica, and case files with impossible numbers.
- It stops with an error, never silently, if a cell gets more particles than it has room for,
  if the weights diverge (seen with 1 and 2 neighbours per ball, in strong flows, and in 7 of 1,200 replicas of the Kn 1 reference case; the old
  code dies in the same way, with "w is NaN"), or above some 45,000 particles per cell. The message names the seed of the lost replica.

### Stop and continue

The run is saved every 120 minutes, or as often as `--save-every MINUTES` says (whole minutes, at least 1), to `<out.csv>.saved`. A save replaces the one before only when it is
complete on the disk, so there is always a good one, also if the program is killed while saving. To continue, give the same command with `--resume`; the
result is the same to the last bit. The number of threads and `--save-every` may differ, everything else must be the same, and is checked
(only `--skip-diverged` can be added, to go on after weights have run away). A damaged file is refused.
Without `--resume` a run does not start over a stopped one. At the end the file is deleted. Its size is about 40 bytes per particle under way (one replica per thread).

### Start away from equilibrium

In "parameters" of the case file; every entry is optional, and either one number or a list with one for every cell, from the bottom up:

    "initial_state": {"density_over_mean": [1.2, 1.1, 0.9, 0.8], "temperature_K": [310, 300, 300, 290],
                      "velocity_x_over_most_probable_speed": 0.05, "velocity_y_over_most_probable_speed": 0}

Two streams against each other along x, in a uniform gas without walls and flight (the relaxation problem of the 2008 paper, whose setup is commented out in version 20):

    "homogeneous": true, "initial_state": {"stream_speed_over_most_probable_speed": 0.2}

Density, velocity and temperature stay constant there; `--moments` shows the relaxation: T_x - T_y = 3 (temperature - temperature_y).
The gas is Maxwellian around the values given, and a particle has the weight f_equilibrium/f_start. Below half the reference temperature the variance of these weights is infinite; that is
refused except in plain mode, and so is a cell with density 0, where no particle could carry a weight. As always, snapshot 0 is taken after the first flight.

`--keep-particles FILE` writes the particles of all replicas at the end of the run. `--start-from FILE` starts another run from them, replica i from the i-th that was kept: the same gas and channel (Knudsen
number, cells, particles per cell, reference state), but other walls, time step, neighbours or precision if wanted. In a transient case every ensemble of a replica starts from the same
particles; use many replicas and few samples there.

Validation: `./validate.sh` in the repository root runs everything. The pieces (from the root; long runs on a frozen copy, so that
later builds do not disturb them):

    fastjava/freeze.sh NAME
    python3 tools/validation/run_suite.py full --code "runs/fastjava/versions/NAME/run-case"
    python3 fastjava/tools/random_settings.py --count 20                original, its rules and the fast code at random settings, every step
                                              --starts --restarts       the same from random starts away from equilibrium, the fast code saved and read again after every step
    python3 fastjava/tools/check_restart.py                             the program killed at random moments and continued: the same files
    python3 fastjava/tools/check_start.py                               starts away from equilibrium against plain DSMC and theory
    ... run_suite.py quick --code "python3 fastjava/tools/interrupted.py"      any suite with every run killed and continued
    python3 tools/validation/new_flows.py test                          averages, for flows outside the four reference cases
    python3 fastjava/tools/check_plain.py <case> <result.csv>           plain mode, against the archived DSMC runs
    python3 fastjava/tools/check_variants.py <run-case> <tag> ...       other settings, against the old runs in runs/variants
    python3 fastjava/tools/break_rules.py                               breaks 40 rules one at a time; the exact tests must notice every one
    fastjava/tools/replay_old_code.py                                   the real old code against the test transcription, draw by draw
    fastjava/test.sh long <case.json> <steps> [scan|ordered|grid]       the fast code against the transcription over a long run

Speed: `tools/timing.sh [repeats] [seconds] [old]` (both precisions, 1 and 8 threads, protocol of `profiling/benchmark_baseline.py`; "old"
adds the old code). Quick look: `./bench.sh [vr|dsmc|both] [kn10 kn1 kn0.1 transient]` with `SUFFIX=-single` or `THREADS=8`.
`tools/efficiency.py`: computing needed by VR and plain DSMC for the same error.

**The options in `jvm.options` are part of the program.** Without them the compiler puts vectors on the heap and the code is
several times slower (never wrong).

## How it works

**Storage and step.** Every cell owns a stretch of the particle arrays. A step goes through the cells once: sample, collide, fly.
The flight writes each particle straight into the stretch of its next cell in a second set of arrays, so there is no sort.
Particles that cross a wall land in one of two extra cells and are re-emitted from there at the end of the step. Units are chosen
so that the cell number is the integer part of the height.

**Weights.** The stored weight is the one relative to the global reference. The ratio of the local to the global Maxwellian is one
exponential of a quadratic in the velocity, with constants per cell (profiling/PROFILE.md, S1 to S6).

**Collisions** are the rules of `Cell.collideUsingKDE`, written out in `Collider.java`, in three versions. `Replica.engine`
chooses by a measured cost model; `-Dfastvr.engine=scan|ordered|grid` in `FASTVR_JAVA_OPTS` forces one:

| Class | Used for | Idea |
|---|---|---|
| `ScanCollider` | up to a few hundred particles per cell (Kn 1) | candidate by candidate; neighbours by testing the whole cell |
| `OrderedCollider` | large cells, few collisions (Kn 10) | particles of a cell are kept in order of 12 x 12 velocity bins, which is free if one flies bin by bin; a search reads a few stretches |
| `GridCollider` | large cells, many collisions (Kn 0.1, transient) | velocities collide first, without weights; then all old and new velocities are sorted into a velocity grid and the weights are replayed in the same order |

The replay in `GridCollider` is exact: which pairs collide does not depend on weights unless the bound MX grows; then the rest of
the batch is dropped and redone from that pair. The search has one unpredictable branch: grid columns are as wide as the ball,
so the 3 x 3 columns around a particle always suffice; their blocks of 4 slots are listed first and tested in one loop.

**Plain DSMC** (`PlainSim`) keeps a particle as one record (cx, cy, cz, height). One candidate in four collides at the start value of MX,
which no branch predictor can guess, so every candidate computes its collision and a mask decides whether it counts.

**Random numbers** (`Rng.java`): four interleaved xoshiro256+ generators per replica, started from SplitMix64(seed + replica).
Different seeds give different states, scattered over a period of 2^256; the chance that any two of 1000 replicas overlap is below
2^-180. The 32-bit halves choose the pairs, 53 bits the acceptance, 32 + 32 bits the direction.

**Reproduced on purpose** (PROFILE.md section 8): MX and the carried-over candidate fraction survive from ensemble to ensemble; the
fraction is counted twice in a step in which MX grows; pairs may be a particle with itself; walls replace weights and then share
one factor per wall and step; samples are taken before the collisions of a step. **Not copied:** what the old code does when a time step is so long that a particle hits both walls in it (it is then in the lists of both walls
and total weight is not exactly kept; the new code treats the second hit after the first); going on with a negative density in a cell when
weights have diverged (the new code stops); showing the plain DSMC temperature where the variance-reduced one comes out negative (the new
code shows the negative one); the integer division in the
velocity, the missing factors in the heat flux (both change only the output).

## Files

`Replica` what all versions share; `Sim`, `SimF` one VR replica in double or single precision, `PlainSim`, `PlainSimF` one plain
replica; `Passes`, `PassesF`, `PassesP` their hot loops; `*Collider(F)` the VR collisions; `Rng`, `FastMath`; `Output` sums to SI units; `RunCase`, `Bench` the two programs; `Prof` phase timers
(`FASTVR_JAVA_OPTS=-Dfastvr.prof=true ./bench.sh`). `test/OldRules` transcribes the old code for the tests in `test/Tests`;
`replay/` checks that transcription against the real old code.
