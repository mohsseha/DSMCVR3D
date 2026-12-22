#!/bin/sh
# Deterministic tests against the rules of the old code. Exit code 0 = passed.
#   test.sh                                     all tests, some seconds
#   test.sh long <case.json> <steps> [scan|ordered|grid|plain]   a long run side by side with the old rules, every step checked
here="$(cd "$(dirname "$0")" && pwd)"
exec java @"$here/jvm.options" $FASTVR_JAVA_OPTS -cp "$here/build" fastvr.Tests "$@"
