#!/bin/sh
# Speed of the new code (and optionally the old one) in all cases, one replica alone and the whole machine, with the common
# protocol of profiling/benchmark_baseline.py. Run it on a quiet machine:
#   tools/timing.sh [repeats, default 3] [seconds per run, default 10] [old]
# "old" also measures the old code (long: about 40 s per run). Results: runs/profiling/bench/*.json and the tables printed here.
here="$(cd "$(dirname "$0")/.." && pwd)"; cd "$here/.."
rep=${1:-3}; sec=${2:-10}; build=${BUILD:-$here/build}
[ -f "$build/fastvr/Bench.class" ] || "$here/build.sh"
for p in "" -single; do for t in 1 8; do
  echo "=== new code, $([ -z "$p" ] && echo double || echo single) precision, $t thread(s)"
  python3 fastjava/profiling/benchmark_baseline.py --allow-busy --label "new$p-t$t" --procs 1 --repeats $rep --seconds $sec --discard 1 \
    --command "java @$here/jvm.options -cp $build fastvr.Bench {case_json} {mode}$p {seed} {warm} {block} {seconds} $t" 2>&1 | grep -v "^raw"
done; done
if [ "$3" = old ]; then
  echo "=== old code, 1 and 8 processes"
  python3 fastjava/profiling/benchmark_baseline.py --allow-busy --label old --procs 1 8 --repeats 1 --seconds $sec --warm-scale 0.5 2>&1 | grep -v "^raw"
fi
