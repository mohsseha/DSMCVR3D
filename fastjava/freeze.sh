#!/bin/sh
# freeze.sh <name>: builds the present sources into runs/fastjava/versions/<name>, so that a long suite run is not
# disturbed by later work. Prints the command to give to run_suite.py --code.
set -e
here="$(cd "$(dirname "$0")" && pwd)"; to="$here/../runs/fastjava/versions/$1"
[ -n "$1" ] && [ ! -e "$to" ] || { echo "usage: freeze.sh <new name>" >&2; exit 1; }
mkdir -p "$to"
cp -r "$here/src" "$here/test" "$here/build.sh" "$here/run-case" "$here/test.sh" "$here/jvm.options" "$to/"
"$to/build.sh"
cd "$to" && pwd
