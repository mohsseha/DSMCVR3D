# Log of the rewrite

Newest entries at the end. Times are nanoseconds per particle per step, one thread, CPU time, variance-reduced (VR) and
plain, from `./bench.sh`, unless stated. "Loaded" = the parameter sweep of the old code held all cores; such numbers are
good for side-by-side comparison only. Every kept change passed `./test.sh` (deterministic comparison with the old rules).

## 1. First complete version (Dec 21, 23:00)

Design: particles stored by cell, one pass per step (sample, collide, fly into the slots of the new cells), wall hits
re-emitted from two extra "wall cells" after the pass. Weights converted to the local reference by one vectorised
exponential of a quadratic. Small cells (up to 400): candidate by candidate, neighbours by scanning the cell. Large cells:
collisions of the velocities first, then the weights replayed on a velocity grid that already holds a slot for every
velocity that will arise in the step.

- Tests: same draws give the same velocities (1e-15), weights (3e-13), MX, carry-over and outputs as `test/OldRules.java`,
  an independent transcription of the old code, in all cell sizes, with MX growing, and in plain mode.
- Quick suite (`runs/fastjava/suite_01_first_quick`): the three steady cases show no difference. The transient is
  DIFFERENT by "noise": 6 to 10% more noise per ensemble than the reference. See entry 3.
- Speed, loaded machine: VR 42 / 27 / 173 / 71 (Kn 10 / Kn 1 / Kn 0.1 / transient), plain 5.0 / 6.0 / 23 / -.
  Old code, also loaded: 871 / 894 / 2264 / 1749 and 96 / 84 / 209 / 153.

## 2. JIT traps

- `toGlobal` (weights back to the global reference) cost 5 times `toLocal`, though it is the same arithmetic. Cause: it
  was inlined into its caller and the compiler then put the vectors on the heap (340 MB/s of garbage). Kernels now live in
  `Passes`, which the start scripts forbid to inline. Kn 10 VR 43 -> 21, Kn 1 27 -> 17. Kept.
- A call inside a hot loop makes the compiler spill registers. Candidate loop 12.3 -> 8.5 ns per candidate after moving
  it into a static kernel without calls (directions after collisions are now drawn ahead). A C version of the same loop,
  without the random numbers, takes 3.9 on the same loaded machine. Kept.
- **A real bug, found by the candidate count and fixed.** Directions were drawn after the candidate numbers of a chunk, from
  the same buffer; a refill then overwrote candidate numbers still in use, so pairs and directions became correlated and MX
  grew twice as fast. It was in commit 357cced but not in the build that made the first quick suite. The replay tests could
  not see it (they supply the random numbers). Now directions have their own buffer, and a production-mode test checks that
  every number handed out for a candidate is fresh and unchanged until used.

## 3. Noise in the transient, quick level

The quick suite calls the transient DIFFERENT ("noise" 1.05 to 1.10 times the reference; limit 1.04) in two independent
runs. Quick uses 5 ensembles per replica, the reference and the calibration 10. MX survives from ensemble to ensemble and
grows, and with a small MX each rejection changes the weights more, so early ensembles are noisier. Test: 16 replicas of 10
ensembles, otherwise identical, give 0.96 to 0.99 and are not rejected (`runs/fastjava/suite_02_transient_10ens`). So this is a
property of the quick level, to be confirmed by the full level, which uses 10.

## 4. Neighbour search (Kn 0.1 and transient), nanoseconds per search, isolated, loaded machine

| Attempt | ns | |
|---|---|---|
| masks of the Vector API, columns of 0.4 v_mp | 159 | replaced |
| sign bit of (distance^2 - eps^2) as mask | 136 | kept as part of the rest |
| finer columns, loop unrolled or not | 126-150 | no gain: every column ends in a mispredicted branch |
| same loop in C with NEON | 122-139 | so Java is not the problem |
| list of blocks of 4 first, then one loop | 125 | not yet better in Java: making the list took 45 ns |
| columns exactly eps wide, so all index ranges are fixed offsets; empty border columns | 85 | kept |
| pairs of particles in one cache line instead of 4 arrays | 76 | kept, mainly for the sort |

Sphere pruning and a two-pass search with neighbour lists were estimated, not tried: no gain expected.

## 5. Candidate loop and grid sort

- Interleaved velocities with vector loads (no bounds tests), squares compared, roots taken two at a time, xoshiro256+ instead of
  ++: 8.5 -> about 7 ns per candidate including its collisions. Kept. Layout alone hardly matters (4.0 to 4.7 ns).
- Grid sort 13.4 -> 9.3 ns per particle: keys with vectors (3.8 -> 1.5 per velocity), no position array, one interleaved array. Kept.

## 6. Flight pass: 3.3 ns, no improvement found

Tried: interleaved pairs (3.8), records of six (3.3), positions first in a separate loop (3.7), two streams of slot
counters (3.5). C needs 3.1. Ablation in C: slot counters 1.8, moving five doubles 2.1. It is limited by the traffic between
L1 and L2 cache, so only smaller data (single precision) or reuse of the same memory would help. Unchanged.

## 7. Few collisions per step: scan and ordered engines

- Kn 1: weights of untouched particles stay in the global reference (no way back for them). 16.7 -> 15.9. Kept.
- Kn 10: particles of a cell kept in the order of 12 x 12 velocity bins by flying bin by bin; no grid sort; local weights computed
  only for the particles used. 21.0 -> 16.5. Kept. Collecting the neighbours 1 by 1 without branches: 0.96 ns per tested particle;
  4 at a time with a branch 1.34, through memory 1.03: not kept.
- Wall hits 65 -> 11 ns each, directions after a collision 6-10 -> 2.9 ns: sine and cosine by polynomials, vectorised, no rejection.
  Kept. (Marsaglia's rejection method, vectorised only in part: 16; made branch-free: slower, 18.)
- More JIT traps: two vector logarithms in one method exceed an inlining limit and allocate 128 bytes per item (16 instead of 5 ns).

After this, loaded machine: VR 15.4 / 14.3 / 139 / 56, plain 4.7 / 5.5 / 18.3 / 8.8.

## 8. State left over between replicas (bug, fixed before any result was used)

A simulation object is reused for the next replica. Directions drawn in advance for the previous replica were then used by the
next one, so the result depended on which thread did what; and the ordered engine kept flags of moved particles. The first full
suite run (`suite_04`) was stopped for this. Now everything is reset, and a test compares 1 thread with 5 threads and a replica
computed alone, bit for bit, for all engines, steady and transient (it fails without the reset).

## 9. Can the tests fail? (Dec 22, 00:10)

16 deliberate mistakes, one at a time (ball radius 1% off, 1.2 for 1.1 in the MX rule, carry-over counted once, weights updated one
after the other, old velocity left in the grid, search one piece short, wall factor missing, actual for nominal particle number, no
weight correction, moved particles forgotten, no global rescale, ...): all caught, except a changed power of the wall temperature
in the wall weight, which has no effect because the factor per wall and step cancels it. (The one that puts the directions into the
candidates' buffer, the bug of entry 2, was tried at 03:10 on the final code, the others at 00:10.)

## 10. First full validation, double precision (`runs/fastjava/suite_05_v04_full`)

Kn 10: PASS, worst difference 0.10% of signal (temperature), 0.51% (heat flux). Kn 1: PASS, 0.27% (temperature), 0.40% (heat flux);
distance from plain DSMC 8.2%, as for the old code (8.0%). Kn 0.1 and transient: see entry 20.

## 11. Attempts that did not help (all reverted)

| What | Before | After |
|---|---|---|
| candidate loop split into a loop of rejections and a method for collisions, to save registers | 8.9 ns per candidate | 9.3 |
| weights of the velocity grid in an array of their own, so that rejections stay in the first-level cache | 77 ns per particle for sort and weights | 88 |
| four independent sets of slot counters in the flight (C): counters alone 1.95 -> 0.67, whole flight | 3.4 | 3.1 (transient 4.0) |

## 12. Quiet machine, first time (Dec 22, 00:40; validation suite paused, `./bench.sh both`)

Median nanoseconds per particle and step, one thread; and nanoseconds per particle and step of the whole machine with 8 threads
(`benchmark_baseline.py`, one repeat).

| | Kn 10 VR / plain | Kn 1 | Kn 0.1 | transient |
|---|---|---|---|---|
| double, 1 thread | 12.3 / 3.9 | 11.0 / 4.6 | 89.8 / 13.8 | 35.1 / 7.1 |
| single, 1 thread | 11.9 / 3.4 | 8.8 / 4.3 | 71 / 13.1 | 26.8 / 6.3 |
| double, 8 threads, machine | 3.4 / 1.1 | 3.1 / 1.2 | 28.2 / 3.6 | 10.8 / 2.5 |

- Four busy performance cores are each about 30% slower than one alone, even at Kn 1 where everything fits in the first-level caches:
  the clock drops. The efficiency cores add 20 to 30%.
- MX in a Kn 0.1 run: 25 after 100 steps, 33 after 5,000, 40 after 20,000 (mean over cells, one replica); candidates per particle
  and step 4.0 rising to 6.2. About one replica in five has a jump of MX early on and then twice the candidates.

## 13. Memory: particles stored once instead of twice (not kept)

Cells as lists of blocks of 64 particles, blocks just read being reused for writing. Flight pass, nanoseconds per particle:
one thread 4.6 to 5.8 against 2.9 to 3.3; four threads 1.5 to 2.9 against 0.9 to 2.5 (machine); eight threads better at 20 x 3,000
(1.23 against 1.63), equal for the transient, worse otherwise. The copying costs more than the saved memory traffic.

## 14. Smaller steps

- Ball average: masking the index to 24 bits lets the compiler fold the address arithmetic, 50 -> 37 instructions per 4 particles,
  89 -> 78 ns (single 66 -> 60). Kept. The same in the candidate loop: no change, not kept.
- Scan of a small cell: two accumulators, far-away slots instead of a tail loop, 83 -> 76 ns. Kept.
- The present code gives bit-identical results to v04 (under validation) at Kn 10, Kn 0.1 and in the transient; Kn 1 differs by the
  order of one sum.

## 15. Which engine for which case (Dec 22, 00:55, quiet machine, double, one thread, 10 neighbours)

Nanoseconds per particle and step (median):

| Particles per cell | Kn 1: scan | ordered | grid | Kn 0.1: scan | ordered | grid |
|---|---|---|---|---|---|---|
| 100 | **11.5** | 39.7 | 26.3 | | | |
| 200 | **13.9** | 28.6 | 20.8 | 106 | 432 | **70** |
| 400 | **17.4** | 25.7 | 19.3 | 167 | 619 | **73** |
| 800 | 24.0 | 26.8 | **18.8** | 255 | 982 | **78** |
| 1600 | 38.5 | 31.9 | **18.5** | 435 | 1525 | **79** |

The first rule (ordered below 0.03 collisions per particle and step) was wrong at Kn 1 with 1,600 particles per cell: 31.9 instead of
18.5. Replaced by a cost model (Replica.engine). The four reference cases keep their engines.

Phases in the quiet state, double, fastest block: Kn 0.1 (85.9): velocities 25.6, sort 7.7, weights 45.9, flight 2.7, conversions 3.0,
sums 0.7, walls 0.4. Kn 10 (12.1): collisions 5.5, flight with walls 6.0, sums 0.7. Not done, estimated at 2 to 5% each: skipping
corner columns in the search, computing a chunk of relative speeds before testing them, one more random-number economy.

## 16. One program with 8 threads, or 8 programs (quiet machine, double, VR)

Million particle steps per second of the machine at Kn 1 / Kn 0.1 / transient: 343 / 37.0 / 95.8 with 8 threads, 333 / 37.2 / 92.8 with 8
programs. Equal within 3%; threads need less memory and start up once.

## 17. Plain mode rewritten (Dec 22, 01:10)

A collision whose branch is mispredicted costs about 20 ns, because the branch is decided late (C: 2.88 against 2.13 ns per candidate
with 4% colliding). In plain DSMC one candidate in four collides. Now every candidate computes its collision and a mask selects:
collision loop at Kn 0.1 10.0 -> 4.4 ns per particle. That needs interleaved velocities, so the plain mode got its own storage, one
record of four numbers per particle, which also makes its flight shorter (3.0 -> 2.4). Sums over records need two (four) independent
sets, otherwise the additions wait for each other (0.65 -> 1.25 ns, with them 0.8).

| quiet, median, one thread | Kn 10 | Kn 1 | Kn 0.1 | transient |
|---|---|---|---|---|
| before, double | 3.9 | 4.6 | 13.8 | 7.1 |
| after, double | 4.1 | 4.3 | 9.7 | 6.1 |
| before, single | 3.4 | 4.3 | 13.1 | 6.2 |
| after, single | 3.4 | 3.8 | 7.5 | 4.4 |

In the VR mode 4 to 8% of the candidates collide at Kn 0.1 and 15% in the transient; break-even is estimated at 9%, so its loop keeps
the branch. VR results are bit-identical before and after this change. Also: wall hits of the ordered engine are collected in one
pass (Kn 10 VR 12.7 -> 12.3, bit-identical).

## 18. Where the time goes in a running simulation, and two more attempts at the search (not kept)

Samples of the macOS sampler matched with the addresses of the compiled kernels (nanoTime timers would disturb the small ones), double,
share of the simulation thread. Kn 0.1: ball averages 38%, candidate loop 21%, rejections 11%, bookkeeping of collisions 7%, random
numbers 5%, flight 5%, scatter, keys and sort 8%, conversions 4%. Transient: ball averages 30%, flight 14%, bookkeeping 11%, candidate
loop 9%, grid sort 16%, conversions 11%. A search costs about 72 ns in place, 54 in isolation.

| Search variant, random queries, loaded machine | ns |
|---|---|
| as it is | 115 |
| distances tested in single precision, weights summed in double, undecided cases repeated in double (exact: 0 of 10,500 searches wrong, 10 repeated) | 111-123 |
| corner columns skipped when the ball does not reach them (exact) | 114-117 |

## 19. Memory order in the replay phase (Dec 22, 01:30, loaded machine, isolated cell, three alternating runs)

- New velocities copied back to the particles from the list in which they arose instead of from their scattered places in the grid:
  sort and replay 87 / 91 / 83 -> 82 / 82 / 77 ns per particle. Bit-identical. Kept.
- Stepping through the 3 x 3 columns without the table of offsets: search 88 -> 98 ns. Not kept.
- Weights in an array of their own once more, now with the address trick of entry 14: sort and replay 84 / 80 / 83 against 80 / 81 / 86.
  No difference; not kept.

## 20. First full validation: PASS in all four cases (`runs/fastjava/suite_05_v04_full`, seed 50000000, exit code 0)

Worst difference from the old code in % of signal, and distance from plain DSMC (old code's distance in brackets):

| | density | velocity x | velocity y | temperature | heat flux | from DSMC, temperature |
|---|---|---|---|---|---|---|
| Kn 10 | - | 0.09 | - | 0.10 | 0.51 | 0.49 (0.41) |
| Kn 1 | - | 0.06 | - | 0.27 | 0.40 | 8.23 (8.01) |
| Kn 0.1 | - | 0.04 | - | 0.17 | 0.36 | 3.98 (3.91) |
| transient | 0.22 | - | 0.65 | 0.35 | 0.80 | 0.48 (0.41) |

The same-code test rejects nothing. Noise per ensemble in the transient is 1.00 times the old code's (limit 1.012), so the rejections at
the quick level (entry 3) came from its 5 ensembles per replica.

## 21. Bit-identical improvements after v04 (Dec 22, 01:40-01:50)

Found with the in-place profile. Loaded machine, alternating runs, results identical to the bit in all cases and both precisions:

| | Kn 1 | Kn 10 |
|---|---|---|
| runs of rejections in a kernel without calls (scan engine); moved particles tested for distance first (ordered engine) | 17.3 -> 16.2 | 19.0 -> 17.6 |
| the same for rejections in the ordered engine | | 17.7 -> 16.5 |
| re-emitted particles handed over and placed in kernels | | 16.6 -> 16.3 |
| search of the ordered engine four slots at a time (double only) | | 14.6 -> 14.0 (less load) |

Against v04, the build of the first full validation, the final code is identical to the bit at Kn 10, Kn 0.1 and in the transient; at Kn 1 commit
76c4683 had changed the order of the terms in the ball average (rounding).

## 22. Validation of the plain mode (Dec 22, 02:00, builds v06/v07; `tools/check_plain.py`, results in `runs/fastjava/plain_v07`)

- Kn 1 against the old code's own plain mode (16 replicas of 6 million steps, 100 particles per cell): no row beyond 3 error bars, rms
  0.6 to 0.9 error bars; worst 0.09% (velocity), 1.1% (temperature), 1.2% (heat flux) of signal, with bars of 0.3 / 2.5 / 2.5%.
- Kn 1 against the archived DSMC (1,000 particles per cell): worst 0.12 / 0.69 / 1.1%, nothing beyond 3 bars.
- Kn 10 against the archive: temperature 0.15%, heat flux 0.30%. Velocity 0.21%, up to 3.2 error bars in one row. This is one
  fluctuation, not ten: a common offset of 0.0085 m/s in all cells (1.7 sigma for the mean velocity of the gas). The slope of the
  profile is 1.68071 against 1.68070 in the archive; both variance-reduced codes have 1.685, the known bias of the method.
- Kn 0.1 against the archive: temperature 0.85%, heat flux 0.76% (bars 1.2%), nothing beyond 3 bars; velocity 0.07% but up to 3.3 bars, again a
  common offset of all cells (-0.024 m/s). Slope of the velocity profile / archive 1.0001 (old VR code 0.9927); without the offset
  the rows deviate by 0.5 error bars rms (Kn 10: 1.1).
- Transient, 3,200 ensembles, against the archive (1.5 million): differences 0.97 to 1.00 error bars rms over 5,400 rows in every quantity, 0.2
  to 0.4% of the rows beyond 3 bars (chance: 0.3%). In % of signal the bars are 2.5 (density), 2.6 (temperature), 5 (heat flux), 6.5
  (vertical velocity): plain DSMC cannot resolve 1% here with so few ensembles.

## 23. Other settings than those of the four cases, against the old code (Dec 22, 02:20-03:30, build v07)

The old code had been run at Kn 1 with other numbers of particles and neighbours (`runs/variants`, `runs/convergence`; 16 replicas each).
New code: 32 to 112 replicas each (`tools/check_variants.py`, results in `runs/fastjava/variants` and `repeat`). Mean temperature above 300 K,
old -> new, difference in % and in error bars (both codes):

| particles | 2 neighbours | 3 | 5 | 10 | 40 |
|---|---|---|---|---|---|
| 400 | 1.2301 -> 1.2323 (+0.2%, +0.4) | 1.2362 -> 1.2301 (-0.5%, -1.2) | 1.2350 -> 1.2326 (-0.2%, -0.4) | 1.2413 -> 1.2456 (+0.3%, +1.0) | 1.3520 -> 1.3474 (-0.3%, -0.9) |
| 1600 | 1.2145 -> 1.2048 (-0.8%, -2.0) | 1.2123 -> 1.2057 (-0.6%, -1.4) | 1.2121 -> 1.2093 (-0.2%, -0.7) | 1.2147 -> 1.2089 (-0.5%, -2.0) | 1.2769 -> 1.2750 (-0.1%, -0.4) |

Slope of the velocity: all within 0.07%, heat flux within 0.75%, at most 2.1 error bars.

What happened on the way. The first 16 old replicas at 1600 particles and 3 neighbours were 1.2% of signal warmer than the new code, 3.2 error
bars, and stayed so when the new code was repeated with fresh seeds (80 replicas). Looked for a cause:
- scan instead of grid engine at the same setting: same result (1.2064 +- 0.0029 and 1.2045 +- 0.0030);
- java.util.Random, drawn as the old code draws it, in the new engines: 1.1998 +- 0.0029; no trend in time after step 400;
- the real old code replayed draw by draw against `OldRules` (`tools/replay_old_code.py`): same particles bit for bit, weights to 1e-10,
  over 1,600 steps and 1.3 million collisions at this very setting, 5,000 steps at 400 particles, 10,000 at 100;
- 8 fresh replicas of the old code (`runs/fastjava/old_again`): 1.1952 +- 0.0070, below the new code. All 24 together: 1.2123 +- 0.0044
  against 1.2057 +- 0.0016.
So the first 16 were an unusual sample. What remains: the five settings with 1600 particles have a common offset of -0.45% of signal,
2.8 error bars; those with 400 particles -0.09 +- 0.19%; the reference cases +0.12 +- 0.11% (Kn 1), 0.00 +- 0.04% (Kn 10), 0.0 +- 0.2% (Kn 0.1).
I take it for chance because the rules are the same step by step (here and in entry 24), but it is not disproved by statistics.

Very few neighbours: a replica with 100 particles and 2 neighbours crashed with an array error (1 of 32 in 300,000 steps). Its weights had
grown without limit. This is a property of the method: with 1 neighbour the old code lost 5 of 16 replicas ("w is NaN"), the new one 7 of
32. The new code now stops with "the weights have diverged" and the seed of the replica (bit-identical otherwise).

## 24. Long side-by-side runs with the old rules (`./test.sh long <case.json> <steps> [engine]`)

After every step the old rules take over the state of the fast code. Rounding then does not add up, and every step of a long run is
checked by itself: all particles, weights, MX, carry-over, sampling sums.

| case | engine | steps | collisions | MX grew | worst velocity | worst weight |
|---|---|---|---|---|---|---|
| Kn 10 | ordered | 2,500 | 378,000 | 43 | 9e-16 | 7e-13 |
| Kn 1 | scan | 15,000 | 751,000 | 41 | 9e-16 | 8e-14 |
| Kn 0.1 | grid | 200 | 3,017,000 | 106 | 1e-15 | 2e-12 |
| transient | grid | 40 | 1,503,000 | 31 | 1e-15 | 1e-12 |
| Kn 1 with 1600 particles, 3 neighbours (entry 23) | grid | 6,000 | 4,808,000 | 110 | 1e-15 | 6e-12 |

And the real old code against `OldRules` with the random numbers it drew itself (`tools/replay_old_code.py`): Kn 10 300 steps, Kn 1 10,000,
Kn 0.1 40, transient 12, plain mode at Kn 1 200: the same random numbers are used in the same order, velocities and positions are equal
bit for bit, weights to 3e-11. So for equal random numbers the new code does what the old one does, in all four cases, and also at the setting that
looked suspicious in entry 23.

## 25. Speed of the final code (Dec 22, 03:30, `tools/timing.sh 1 8`, commit 607e8f6)

Nanoseconds per particle and step, sampling included; one window of 7 s each. My validation suite was stopped for it, the machine
88 to 91% idle at the start (78% before the third block); 8 threads = 8 independent replicas in one program, wall time of the whole machine.

| | | Kn 10 | Kn 1 | Kn 0.1 | transient |
|---|---|---|---|---|---|
| double, 1 thread | VR | 10.2 | 10.3 | 88.2 | 33.9 |
| | plain | 4.0 | 4.3 | 9.5 | 6.1 |
| | ratio | 2.6 | 2.4 | 9.3 | 5.5 |
| double, 8 threads | VR | 2.4 | 2.7 | 26.0 | 10.2 |
| | plain | 1.0 | 1.1 | 2.8 | 2.4 |
| | ratio | 2.5 | 2.5 | 9.4 | 4.3 |
| single, 1 thread | VR | 10.3 | 8.3 | 71.0 | 25.8 |
| | plain | 3.4 | 3.6 | 7.6 | 4.6 |
| single, 8 threads | VR | 2.3 | 2.0 | 18.8 | 7.3 |
| | plain | 0.8 | 0.9 | 2.0 | 1.4 |

Old code, 8 programs at once, whole machine (from the times of its reference replicas, `run_suite.py`; plain from `kn1_dsmc_n100`): VR
118 / 128 / 307 / 211, plain at Kn 1 10.8. So for the whole machine the new code is 48 / 47 / 12 / 21 times faster (VR), 10 times at Kn 1 (plain).
One core of the old code has only been measured on the loaded machine (PROFILE.md): VR 871 / 894 / 2264 / 1749, plain 96 / 84 / 209 / 153.

**Work for the same error** (`tools/efficiency.py`, variances from suite_05 and entry 22, costs from the first two rows): variance per
sample of plain over VR, and in brackets the computing plain needs over that of VR.

| | density | velocity x | velocity y | temperature | heat flux |
|---|---|---|---|---|---|
| Kn 10 | 17 (6.6) | 6.5 (2.5) | 21 (8.2) | 11 (4.5) | 9.0 (3.5) |
| Kn 1 | 68 (28) | 28 (12) | 55 (23) | 29 (12) | 28 (12) |
| Kn 0.1 | 18 (2.0) | 4.1 (0.45) | 14 (1.5) | 8.2 (0.9) | 5.8 (0.6) |
| transient | 417 (75) | 265 (48) | 262 (47) | 149 (27) | 94 (17) |

At Kn 0.1 with this wall speed (0.15) variance reduction does not pay for velocity, temperature and heat flux. The variance of VR
should fall with the square of the signal (theory of the method, not measured here), that of plain DSMC does not.

## 26. Final full suites, build v07 (= the final code up to bit-identical changes)

`runs/fastjava/suite_08_v07_full_double`, seed 80000000. Worst difference from the old code in % of signal (3 error bars); in brackets the
distance from plain DSMC, new / old:

| | velocity x | temperature | heat flux |
|---|---|---|---|
| Kn 10 PASS | 0.07 (0.20) [0.28 / 0.25] | 0.09 (0.23) [0.41 / 0.41] | 0.14 (0.66) [0.67 / 0.62] |
| Kn 1 PASS | 0.06 (0.08) [1.63 / 1.63] | 0.33 (0.63) [8.20 / 8.01] | 0.54 (0.78) [3.09 / 3.64] |
| Kn 0.1 PASS | 0.02 (0.08) [0.58 / 0.59] | 0.31 (0.67) [3.82 / 3.91] | 0.42 (0.78) [2.44 / 2.84] |
| transient PASS | density 0.19 (0.22), vertical velocity 0.64 (0.68) | 0.36 (0.33) [0.49 / 0.41] | 0.79 (0.69) [1.03 / 0.89] |

RESULT: PASS, exit code 0; the same-code test rejects nothing; total mass kept to 2e-16; noise 0.89 to 1.10 times that of the old code in the
steady cases, 1.00 in the transient. (The suite was stopped and continued several times for timings and side runs; only its wall time suffers.)

## 27. Single precision, full suite: not validated (Dec 22, 04:40-05:00)

Kn 10: PASS (`suite_09_v07_full_single_a`, seed 90000000): 0.12 / 0.14 / 0.29% (velocity, temperature, heat flux), bars 0.19 / 0.21 / 0.72.
Kn 0.1: only the quick level (`suite_09_v07_quick_single_kn01`): INCONCLUSIVE, not rejected, as normal for it. Transient: not run.

Kn 1: **ERROR**, NaN in the output. Traced to one replica (seed 90100008, step 48,717): a fast particle had reached weight 13 in a cell of
114 particles; the variance-reduced estimate of the cell's temperature fell to 0.03 to 0.1 of the reference; the ratio of the local to the global
Maxwellian then needs exp(-90) and less, and the float exponential returned garbage below e^-87 instead of a tiny number.
- Fixed: the float exponential is limited to its range (test added). In double precision the range ends at e^-708; there a check now
  stops the run if an estimate ever gets that low. Everything else is unchanged to the bit (short runs in all cases and both precisions, and
  the complete double run of Kn 1 of entry 26, 80 replicas of 300,000 steps, byte for byte).
- With the same seeds the replica is still lost, now with a message: its temperature estimate falls to 0.029.
- Is that due to single precision? Largest weight in 80 replicas of 100,000 steps each, double / single: above 3 575 / 616 times, above 4 51 / 39,
  above 5 12 / 8, above 10 2 / 0. No: the excursions are the method's, at 100 particles per cell. In double precision
  no replica was lost in 160 of 300,000 steps (suites 05 and 08), nor in the 144 of the old code; the old code would stop with "w is NaN".
- With a fresh seed (`suite_11_v08_single_kn1_fresh`, seed 97000000) Kn 1 passes: 0.06 / 0.45 / 0.50%, bars 0.08 / 0.66 / 0.78, no replica lost.

State of the variant: passes at Kn 10 and, except for one lost replica in about 150, at Kn 1; Kn 0.1 and the transient still need the full level:
`python3 tools/validation/run_suite.py full --code "runs/fastjava/versions/v08/run-case --precision single" --case tier2_kn0.1_couette_heating --case
tier3_kn0.1_transient_temperature_step --dsmc --keep-going` (about 45 minutes).

Speed of the final build, checked once more at 05:00 (one thread, median of 4 s): double VR 10.5 / 10.7 / 91 / 35, single VR 9.7 / 8.2 / 69 / 26.

## 28. After the end of development (Dec 22, 06:19-07:17)

- Final timings of old and new code on the quiet machine: RESULTS.md. They replace the old code's figures in entry 25.
- Entry 3 confirmed: the old code itself is DIFFERENT by "noise" at the quick level of the transient (1.06 to 1.10 times the reference, limit
  1.04; `runs/fastjava/old_code_quick_transient`). The quick level is at fault: 5 ensembles per replica, the calibration has 10.
- Single precision, full level: Kn 0.1 PASS (0.03 / 0.24 / 0.25% for velocity, temperature, heat flux), transient PASS (density 0.21, vertical
  velocity 0.62, temperature 0.36, heat flux 0.69%), same-code test not rejected (`suite_12_v08_full_single_b`). With entry 27 all four cases
  have passed, with the lost replica at Kn 1 as the open point.

## 29. Pointers against moving the particles, and what the vectors bring (Dec 22, morning, quiet machine, one thread)

`profiling/micro/Ptr.java <cells> <per cell> ptr|data`, nanoseconds per particle; `Nb.java <particles>`, 96 neighbour tests in scalar code.

| | 24 x 100 | 20 x 3,000 | 60 x 7,500 |
|---|---|---|---|
| flight, particle number put into the list of its cell | 1.7 | 1.8 | 1.6 |
| flight, five doubles copied into the stretch of the cell | 2.6 | 3.1 | 3.2 |
| one pass over all cells through the lists | 1.2 | 2.9 | 4.4 |
| one pass over all cells, side by side | 1.0 | 1.0 | 1.0 |

A neighbour search takes 2.0 to 2.2 times as long through scattered numbers (60,000 and 450,000 particles; the figure for 2,400 is not reliable).

The five main vector loops (moments, toLocal, toGlobal, scanMean, ballMean) replaced by plain loops, VR, double, median of two runs, vector / plain
loops: Kn 10 9.7 / 10.8, Kn 1 10.0 / 19.7, Kn 0.1 85 / 178, transient 33 / 66. Part of the gain is that the vector form has no unpredictable branch.

## 30. Random settings against the original code: one bug, two harmless differences, one property of the method (Dec 22, afternoon)

`tools/random_settings.py`: the original code runs at a random setting, its random numbers go into OldRules, and OldRules is compared with
the fast code, every particle after every step. First run, 200 settings (seed 2000, build 2d8500f), 40.7 million collisions: 187 the same, 5 diverged,
8 failed. Every failure was traced:

- **Bug, fixed before that run** (found at settings 2002 and 2012 in a first attempt). When a pair raises MX, the number of candidates is
  computed again, with the carry-over that the first computation left, and with fewer than about ten candidates it can come out one
  smaller. The old code finishes the pair and then compares with the new number. The grid engine dropped the pair if it was the last one; the scan, ordered
  and plain engines went on to one candidate too many. The four reference cases: byte-identical with and without the fix (8 replicas of 60,000 steps
  at Kn 1, shorter in the others), so entries 20 and 26 stand. Regression tests "few candidates" added; the old engines fail them.
- **Weights that run away** (settings 2091, 2187, 2198). A cell's density estimate can become negative. The old code goes on, the new one produced NaN
  and stopped a step later; it now stops at once and says why.
- **Negative temperature** (2147). The old code then prints the plain DSMC temperature. The new one prints the negative number. Output only.
- **Particles that hit both walls in one step** (2153, time step a third of a flight across the channel). Not the same factor for the weights, see README.
  Settings now stay below a fifth.
- The rest was the comparison itself: one weight of 1e-4 with an absolute error of 2e-13 (2082), and the next point.

**Equilibrium is unstable at low Knudsen number.** In settings 2038, 2067 and 2147 the walls neither moved nor differed in temperature, so all weights should stay 1. The
rounding errors grew exponentially instead. (The replay therefore now takes over the original's state after every step.) Noise of the velocity in a cell over the most
probable speed, without any signal, T mean collision times after a start with weights exactly 1; 4 replicas, one snapshot each, so only the order of magnitude counts:

| | T = 5 | 40 | 100 | 200 | 400 |
|---|---|---|---|---|---|
| Kn 0.1, 3,000 per cell, 10 neighbours (reference case) | 1e-17 | 3e-13 | 6e-8 | 2e-3 | 7e-6 |
| Kn 0.1, 300, 10 | 5e-17 | 5e-14 | 4e-10 | 1e-3 | 2e-4 |
| the same, ORIGINAL code | 3e-16 | 1e-13 | 1e-9 | 3e-3 | 1e-4 |
| Kn 0.1, 300, 30, ORIGINAL code | 2e-16 | 6e-16 | 8e-16 | 7e-16 | 8e-16 |
| Kn 0.1, 3,000, 30 | 4e-18 | 5e-15 | 3e-14 | 2e-13 | 2e-12 |
| Kn 0.1, 3,000, 5 | 3e-17 | 1e-11 | 2e-3 | stopped | stopped |
| Kn 1, 100, 10 (reference case) | 1e-17 | 3e-17 | 3e-17 | 3e-17 | 2e-17 |
| Kn 10, 3,000, 10 (reference case) | 0 | 0 | 0 | 0 | 0 |

So at Kn 0.1 with 10 neighbours a long steady run has a noise floor that does not depend on the signal; the averaging over more neighbours removes it, or slows it
down very much. At Kn 1 and 10 it is not there. The transient reference case ends after 16 collision times, before it matters (1e-14 at T = 15). How the growth
rate depends on Knudsen number, neighbours, particles and time step has not been measured.

## 31. Review of the whole version, and more flows against the original (Dec 22, afternoon to night)

**Review** by a second reader that had not written the code. It found no difference in the collision, wall and weight rules. What it found, all fixed:

- Particles were lost when they flew 14 to 15 cells below the bottom wall in one step (time steps of 4 cell heights and more at the most probable speed; far
  outside any case here). Fixed, tested (`longFlights`); time steps above 2.7 cell heights are now refused.
- More than 2^24 particle slots would have mixed up particle numbers. Now refused.
- Impossible case files were accepted, an unwritable output file was noticed only after the run. Now refused at the start.
- Tests that could pass without comparing: a NaN in the replay counted as equal, any failure of the fast code counted as "diverged", the averages test passed
  with nothing to test, single precision stopped comparing after the first particle that changed cells. All strict now. Rules broken on purpose
  (NaN, the lost particles) are noticed.

Output is byte-identical to the build before (ver21a) in the four reference cases, both modes, both precisions, short runs.

**Random settings**, `tools/random_settings.py` with the strict checker (the 13 settings flagged in entry 30 pass it too, or run away in step), original -> written-out rules -> fast code, every particle after every step:

| seed | settings | the same | weights ran away | different | collisions |
|---|---|---|---|---|---|
| 3000 | 200 | 185 | 15 | 0 | 46.3 million |
| 4000 | 400 | 379 | 21 | 0 | 78.6 million |
| 10000 | 200 | 187 | 13 | 0 | 44.7 million |

"Ran away" counts only if both links agree until then. Setting 4050 was flagged at first: both codes reach NaN in the same step, which the checker did not know.
Largest differences: original to rules, velocity 0 and weight 1e-9; rules to fast code, velocity 2e-15 and weight 4e-11.

**Eight flows as averages**, `tools/validation/new_flows.py`, independent random numbers, twice as many replicas of the fast code. Amplitude of the departure from
equilibrium, fast code against original in %, one standard error:

| flow | replicas, original | smallest p-value | velocity | temperature | heat flux |
|---|---|---|---|---|---|
| mixed, Kn 0.3 | 160 | 0.46 | +0.03 +- 0.03 | +0.05 +- 0.06 | -0.04 +- 0.03 |
| heat, Kn 3 | 160 | 0.35 | - | +0.04 +- 0.05 | 0.00 +- 0.01 |
| startup, Kn 1 | 200 | 0.50 | +0.01 +- 0.03 | +0.14 +- 0.37 | -0.74 +- 0.61 |
| tiny_signal, Kn 1 | 160 | 0.27 | +0.02 +- 0.04 | - | - |
| many_neighbours, Kn 0.1 | 160 | 0.30 | - | -0.02 +- 0.04 | -0.01 +- 0.05 |
| strong, Kn 0.5 | 160 | 0.15 | +0.02 +- 0.02 | -0.13 +- 0.09 | +0.09 +- 0.05 |
| free, Kn 20 | 160 | 0.21 | -0.08 +- 0.10 | +0.24 +- 0.15 | +0.02 +- 0.02 |
| heat_startup, Kn 0.3 | 200 | 0.46 | - | -0.03 +- 0.04 | -0.02 +- 0.07 |

None is different (that would need a p-value below 0.0025). In "strong" one of 320 replicas of the fast code ran away, none of 160 of the original.

**How often weights run away.** Flow "runaway": as "strong", but 400 particles per cell and 10 neighbours. A first comparison, 2 of 160 replicas of the original and 24 of 640 of the fast
code, left the question open whether the fast code loses more. Repeated with other random numbers: 13 of 480 (2.7%) and 17 of 960 (1.8%), p = 0.25. So no. The
averages of the surviving replicas agree (smallest p-value 0.23; velocity -0.01 +- 0.02%, temperature +0.10 +- 0.08%, heat flux -0.02 +- 0.04%). The two codes
do not stop at the same place: the fast one as soon as a density estimate is negative, the original at "w is NaN". Of the first 24 lost replicas, 22 also died under
the original's rules 1 to 15 steps later, and 2 recovered.

**The Kn 1 reference case loses replicas too.** The first full validation from a fresh clone ended with ERROR there: seed 201100020 ran away after 57,000 steps (largest
weight 2.4, 6.6, 20, 118, then infinite, within 20 steps). Builds v07, v08 and ver21a lose the same replicas; entries 20 to 28 happened to use seeds without one, so
"the lost replica" of entry 27 was not a matter of single precision. Rate: 7 of 1,200 replicas of 300,000 steps. All 7 states given to the original's rules: dead
within 1 or 2 steps, every one. The original lost 0 of 144, where 0.8 are to be expected. `run_suite.py --allow-lost` (used by `validate.sh`) now counts lost replicas
and compares the rate instead of ending with an error; the case passes at those seeds with 2 of 80 lost (velocity 0.07%, temperature 0.55%, heat flux 0.36%).

**Do the tests notice mistakes?** `tools/break_rules.py` breaks one rule at a time in a copy and runs `test.sh`. First run: 26 of 28 noticed. One of the
other two was no mistake (a constant factor in the wall weights cancels in the rescaling; replaced by a real one). The other was a gap: nothing noticed if
particles that cross the whole channel within one step got lost there. New test `acrossTheChannel` (none lost, equilibrium stays equilibrium; all engines,
plain mode, both precisions): the code was right. Now 28 of 28. The averages: with 2% too many collision candidates `new_flows.py test` says DIFFERENT for
both flows tried (startup, velocity +0.35 +- 0.03%; heat_startup, heat flux -0.54 +- 0.07%).

**Timings** repeated with the final code: unchanged (Kn 10 9.9, Kn 1 10.2, Kn 0.1 88, transient 34 ns, one thread, double).

**The whole validation from a fresh clone** (Dec 23, 02:01 to 03:57, commit 3b28ada): `./validate.sh extensive` ends with "nothing wrong found". Exact tests, 200 random
settings (seed 10000 above), 28 of 28 broken rules noticed, long replays of the original, 9 flows none different, four reference cases PASS:

| case | velocity along the walls | temperature | heat flux | velocity across |
|---|---|---|---|---|
| Kn 10 | 0.11 | 0.07 | 0.33 | - |
| Kn 1 (2 of 80 replicas ran away, 0 of 144 of the original, p = 0.13) | 0.07 | 0.55 | 0.36 | - |
| Kn 0.1 | 0.01 | 0.11 | 0.25 | - |
| Kn 0.1, temperature step in time | - | 0.34 | 0.75 | 0.68 |

Worst cell, % of the signal. In the transient the worst of thousands of rows is 4.0 error bars off, where chance allows 5.5. The clone was
validated twice, with the same seeds, so the second time is no new evidence for the averages.

**The open question of entry 23 is closed** (Dec 23, `new_flows.py original open_question`, 8 hours, then `test`). Reference case Kn 1 with 1,600 particles per cell
and 3 neighbours, new random numbers for both codes, 288 replicas of the original and 576 of the fast code, none lost. The question was fixed beforehand:
is the mean temperature above 300 K lower than the original's by 0.45%? Original 1.2121 +- 0.0009, fast code 1.2135 +- 0.0007: +0.12 +- 0.09%. So no;
the -0.45 +- 0.15% was chance. Nothing else differs either: smallest p-value 0.35, velocity 0.00 +- 0.01%, heat flux +0.04 +- 0.07%.

## 32. MIT license; copied code out of the original (Dec 24)

`myUtils.java` held code from elsewhere: `erf` from a Princeton course page (nothing called it; deleted, with an unused array, constant and empty function
next to it), and the routines that save, load and delete files, from tutorials (written anew). Nothing else in `edu/` changed but the two copyright lines.
Three runs with fixed seeds (steady, transient, plain; 2, 5 and 2 ensembles) before and after: printed results identical, result files identical
except for the two bytes of a time stamp, in which two runs of the old code differ as well. A restart file of the old code loads in the new one.
`./validate.sh quick` and the long replays pass with the edited source. (The first try still used classes compiled from the old source:
`run_java_check.py` kept what it had built once. It now builds again when `edu/` has changed.)

## 33. Other starts, and runs that can be stopped (Dec 24)

New: a run can start from profiles or two streams (`initial_state`, `homogeneous`), from the particles of another run (`--keep-particles`, `--start-from`), and
it is saved every 120 minutes (`--save-every`, at least 1) and continues with `--resume`, to the last bit. How: README.md. All that the next
step depends on is saved: particles, MX, carry-over, sum of the weights, sums so far, random generator with its unused numbers and directions, order of
the particles in the ordered engine. 20 output files (both modes, both precisions, four reference cases) are the same before and after, byte by byte.

**Stopped runs.** `check_restart.py`: killed at random moments and continued, all engines, modes and precisions, also with other numbers of threads: the same
files. Damaged saves and saves of other runs are refused. The clock saved at 60 and 120 s. All four reference cases at full length,
every half killed 6 times (`interrupted.py`): PASS.

**Other starts, step by step.** `random_settings.py --starts --restarts`: the original is given the particles of a random start; the fast code is saved, thrown away and
read after every step. Seeds 30000 and 40000, 400 settings, 68 million collisions: 342 the same, 58 with runaway weights, none different (after the correction below).

**Other starts, averages.** `check_start.py`: the first snapshot is the profile asked for; its decay agrees with plain DSMC; two streams relax at 0.813 +- 0.006 per
collision time, theory for hard spheres 0.816. The three steady reference cases started from the opposite of the flow the walls want: PASS (Kn 1: 2 of 80
replicas lost, original 0 of 144, p = 0.13). The method's bias shows in the density of the decaying profile: beyond the errors 0.125%, 0.061%, 0.023% with 250, 1,000,
4,000 particles per cell, about 0 in plain DSMC. The test uses 10,000.

**One bug found, older than this work.** 3 of the 200 settings of seed 30000 failed: two streams, about 100 particles per cell, weights running away. Not the restarts (the same
without them), nor rounding of the input (30 changes in the last bit move the rules by 1e-14; the fast code was 1e-8 off, by one factor for a whole
cell). The scan and ordered engines got a cell's new sum of weights as old sum + change. If one particle holds nearly all the weight and loses it in a collision, that
is a difference of two equal numbers: 1e-8 off when the sum falls by 1e7, worthless when it falls by 1e16. Now the weights are added up
in that case. The three settings then agree to 1e-12 in all engines. (First only for sums that fell by 1,000. Seed 50055 then showed a milder form, 2e-9 after 9 million
candidates in one cell; now they are added up whenever the sum halved, a collision made a weight as large as the sum, or there were more than 2 candidates per particle.) New test "weights running away" and breakage 12, which is the old bug. Runs whose weights do not
run away are not affected (the 20 files are the same).

**Review by a second reader** (no race, deadlock or forgotten state found). Corrected: cells of density 0 refused in vr mode; kept particles go to disk one by one;
a replica that fails no longer blocks the saves; the time-step check knows hot and drifting starts; the kill test must show that replicas were continued in the
middle. Left as it is: a kill between writing the result and deleting the save leaves a save that is no longer needed.

One of the runs above took 111 minutes instead of 18. Repeated with the same build and seeds: 18 minutes and the same file. It was the machine.

Do the tests notice mistakes? 40 of 40.

**Timings** before and after, alternately, one thread, quiet machine: the same within 0.1 ns (Kn 10 9.9, Kn 1 10.1, Kn 0.1 89, transient 33.4 ns).

**First full validation from a fresh clone** (Dec 24, 21:58 to Dec 25, 00:35, SEED=5, commit e552039): 10 of 11 steps ok, the four reference cases PASS, 9 flows none different, 40 of 40.
One of 200 random starts failed (50055): the carry-over was 1.7e-8 of a candidate off, limit 1e-8. It is what remains of the number of candidates, 120,000 in that cell, whose
bound MX agreed to 3e-14: rounding, and the rules differ from themselves in the same way. The test now takes the difference relative to the number of candidates.

**Repeated with the corrected code** (Dec 25, 01:37 to 05:18, commit 60d4dc4, another fresh clone). First 600 random starts, saved and read after every step (seeds
30000, 40000, 50000), then `SEED=6 ./validate.sh extensive`, 2 h 37 min: all 11 steps ok. Random starts together with seed 60000: 800 settings, 131 million
collisions, 694 the same, 106 with runaway weights (the same up to that step), none different. Random settings from equilibrium: 188 the same, 12 runaway, none different. Four reference cases PASS, 9 flows none
different, 40 of 40 breakages noticed.
