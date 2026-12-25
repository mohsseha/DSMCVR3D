#!/bin/sh
# Is the fast code still the original one?
#
#   ./validate.sh quick        12 minutes: exact tests, 20 random settings, stopped and continued runs,
#                                             short runs of the four reference cases
#   ./validate.sh full         2 hours: 60 random settings, new flows, the four reference cases at 1% of signal
#   ./validate.sh extensive    3 hours: the same with 200 random settings, long replays of the original code,
#                                             and 40 rules broken on purpose, which the exact tests must notice
#
#   SEED=n ./validate.sh ...   other random numbers and other random settings (default 1)
#
# Times are for an Apple M1. Needs a JDK (written with 23) and Python 3 with numpy. Exit code 0: nothing wrong was found.
# "quick" cannot prove agreement: its short runs end INCONCLUSIVE for a correct code. Details: README.md, "How we know".
cd "$(dirname "$0")" || exit 4
level=${1:-quick}; seed=${SEED:-1}; bad=0
case $level in quick) settings=20 sec=3;; full) settings=60 sec=5;; extensive) settings=200 sec=10;; *) sed -n 2,12p "$0"; exit 4;; esac
out=runs/validate/$(date +%Y-%m-%d_%H%M%S)_$level; mkdir -p "$out"
step() {   # step <name> <exit codes that are good> <command ...>
  name=$1; good=$2; shift 2
  printf '%-52s' "$name"; t0=$(date +%s)
  "$@" > "$out/$(echo "$name" | tr ' ,' '__').log" 2>&1; code=$?
  case " $good " in *" $code "*) echo "ok, $(( ($(date +%s) - t0 + 30) / 60 )) min";; *) echo "FAILED (exit $code), see $out"; bad=1;; esac
}
step "build" 0 fastjava/build.sh
step "exact tests, step by step" 0 fastjava/test.sh
step "original against fast code, $settings random settings" 0 python3 fastjava/tools/random_settings.py --count $settings --seconds $sec --seed $((seed * 10000)) --workers 6
step "the same from other starts, restarted every step" 0 python3 fastjava/tools/random_settings.py --starts --restarts --count $settings --seconds $sec --seed $((seed * 10000)) --workers 6
step "runs killed and continued, to the last bit" 0 python3 fastjava/tools/check_restart.py $([ $level = quick ] && echo --short)
step "starts away from equilibrium, physics" 0 python3 fastjava/tools/check_start.py --seed $seed
[ $level = extensive ] && step "rules broken on purpose are noticed" 0 python3 fastjava/tools/break_rules.py
[ $level = extensive ] && step "original code, long replays" 0 python3 fastjava/tools/replay_old_code.py
if [ $level = quick ]; then
  step "four reference cases, short" "0 2" python3 tools/validation/run_suite.py quick --keep-going --allow-lost --code fastjava/run-case --seed $((200000000 + seed * 1000000)) --out "$out/suite"
else
  step "new flows, averages" 0 python3 tools/validation/new_flows.py test --seed $((800000000 + seed * 1000000))
  step "four reference cases, short, killed and continued" "0 2" python3 tools/validation/run_suite.py quick --keep-going --allow-lost --code "python3 fastjava/tools/interrupted.py" --seed $((400000000 + seed * 1000000)) --out "$out/suite_killed"
  step "four reference cases, full" 0 python3 tools/validation/run_suite.py full --keep-going --allow-lost --code fastjava/run-case --seed $((200000000 + seed * 1000000)) --out "$out/suite"
fi
[ $bad = 0 ] && echo "nothing wrong found; logs in $out" || echo "SOMETHING FAILED; logs in $out"
exit $bad
