# Old Java code against the new one: final measurements

2026-12-22, 05:03 to 06:19, commit `c33c8a2`, Apple M1 iMac (4 performance + 4 efficiency cores), OpenJDK 23, double precision.
Nothing else was running except the desktop. Same script, cases, particle numbers, warm-up steps and sampling for both codes;
median of 3 repeats. The new code was measured before and after the old one: medians agree within 3%. Raw data:
`runs/profiling/bench/final_*.json`, log and scripts in `runs/fastjava/final_timing/` (not in git).

## Speed

Nanoseconds per particle per step, one core:

| | Kn 10 | Kn 1 | Kn 0.1 | transient |
|---|---|---|---|---|
| old, variance-reduced | 476 | 491 | 1192 | 669 |
| new, variance-reduced | 10.0 | 10.2 | 89 | 34 |
| **gain** | **48x** | **48x** | **13x** | **20x** |
| old, plain DSMC | 52.5 | 48.2 | 113 | 73.7 |
| new, plain DSMC | 4.0 | 4.3 | 9.7 | 6.1 |
| gain | 13x | 11x | 12x | 12x |

Whole machine, 8 replicas at once, million particle-steps per second:

| | Kn 10 | Kn 1 | Kn 0.1 | transient |
|---|---|---|---|---|
| old, variance-reduced | 9.1 | 8.9 | 3.6 | 5.2 |
| new, variance-reduced | 368 | 354 | 38 | 93 |
| **gain** | **40x** | **40x** | **10.5x** | **18x** |
| old, plain DSMC | 88 | 97 | 42 | 50 |
| new, plain DSMC | 923 | 893 | 334 | 418 |

Cost of a variance-reduced step in plain DSMC steps:

| | Kn 10 | Kn 1 | Kn 0.1 | transient |
|---|---|---|---|---|
| old over old plain, one core | 9.1 | 10.2 | 10.6 | 9.1 |
| **new over new plain, one core** | **2.5** | **2.4** | **9.2** | **5.5** |
| new over new plain, whole machine | 2.5 | 2.5 | 8.7 | 4.5 |
| new variance-reduced over OLD plain, one core | 0.19 | 0.21 | 0.79 | 0.46 |

Complete jobs through the suite adapters (8 replicas, start-up and output included), seconds:

| | Kn 10 | Kn 1 | Kn 0.1 | transient |
|---|---|---|---|---|
| job, per replica | 8,000 steps | 20,800 steps | 2,000 steps | 2 ensembles |
| old | 214 | 47 | 274 | 148 |
| new | 6.8 | 2.0 | 28 | 8.2 |
| gain | 32x | 24x | 9.8x | 18x |

These jobs are short; the 1 to 2 s of start-up of the new code weighs on the first two.
The figures in LOG.md entry 25 for the old whole machine came from old run logs and are 7 to 15% too slow; use the ones here.
The single-core figures of the old code in `profiling/PROFILE.md` were taken on a loaded machine and are about 1.8 to 2.6 times too slow.

## Computing for the same error

Computing time plain DSMC needs divided by that of the variance-reduced code, both new, one core, for equal error bars
(`tools/efficiency.py`, LOG.md 25). It counts noise only, not the bias of the method, and holds for the signal of each case.

| | velocity x | velocity y | temperature | heat flux |
|---|---|---|---|---|
| Kn 10 | 2.5 | 8.2 | 4.5 | 3.5 |
| Kn 1 | 12 | 23 | 12 | 12 |
| Kn 0.1 | **0.45** | 1.5 | **0.9** | **0.6** |
| transient | 48 | 47 | 27 | 17 |

Below 1, plain DSMC is the cheaper method. The Kn 0.1 case has a fast wall (0.15 most probable speeds); the advantage should grow
with the inverse square of the signal (theory, not measured here).

## Correctness

- Full suite, double precision: PASS in all four cases, twice, with different seeds (builds v04 and v07; the final commit gives
  byte-identical output to v07 in short runs of all four cases).
- With the same random numbers the new code follows the old rules step by step in all four cases, to rounding.
- Plain mode: agrees with the archived DSMC in all four cases and at Kn 1 with the old plain mode. One velocity row each at Kn 10 and
  Kn 0.1 lies 3.2 to 3.3 error bars out (0.21% and 0.07% of signal).

## Open

Nothing. The 0.45 +- 0.15% lower mean temperature at Kn 1 with 1,600 particles per cell (LOG.md 23 and 27) was chance: +0.12 +- 0.09% in the
long comparison (LOG.md 31).

## Single precision (separate variant, `--precision single`, off by default)

| | Kn 10 | Kn 1 | Kn 0.1 | transient |
|---|---|---|---|---|
| ns per particle per step, one core | 9.9 | 8.2 | 72 | 26 |
| whole machine, million particle-steps per second | 409 | 462 | 52 | 130 |
| gain over the old double code, whole machine | 45x | 52x | 14x | 25x |
| full suite | PASS | PASS with a fresh seed | PASS | PASS |

At Kn 1 one replica of about 150 was lost to diverging weights in an earlier run (LOG.md 27); in double precision none of 160 were.
Last two cases: `runs/fastjava/suite_12_v08_full_single_b`.
