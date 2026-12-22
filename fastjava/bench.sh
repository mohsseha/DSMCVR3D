#!/bin/sh
# Quick speed check: [SUFFIX=-single] ./bench.sh [vr|dsmc|both] [cases...]   (kn10 kn1 kn0.1 transient); CPU time, one thread
here="$(cd "$(dirname "$0")" && pwd)"; R="$here/../references"
mode=${1:-both}; [ $# -gt 0 ] && shift
[ $# -eq 0 ] && set -- kn10 kn1 kn0.1 transient
B=${BUILD:-$here/build}
for c in "$@"; do
  case $c in
    kn10) f=tier1_kn10_couette_heating; w=1500; b=20;;
    kn1) f=tier2_kn1_couette; w=15000; b=200;;
    kn0.1) f=tier2_kn0.1_couette_heating; w=250; b=3;;
    transient) f=tier3_kn0.1_transient_temperature_step; w=50; b=1;;
  esac
  for m in vr dsmc; do
    [ $mode = both ] || [ $mode = $m ] || continue
    java @$here/jvm.options $FASTVR_JAVA_OPTS -cp "$B" fastvr.Bench $R/$f/case.json $m$SUFFIX 800000 ${WARM:-$w} $b ${SECONDS_PER:-5} ${THREADS:-1} summary 2>&1 | grep -v "Using incubator"
  done
done
