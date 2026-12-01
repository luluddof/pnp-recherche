#!/bin/bash
L=/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/r6b/logs
declare -A seen
n=0
while true; do
  for f in $L/*.out; do
    c=$(grep -cE 'HIT|CRITICAL|FAILED|Traceback|Error|SAT!|worker done|Killed' $f)
    if [ "${seen[$f]:-0}" != "$c" ]; then grep -E 'HIT|CRITICAL|FAILED|Traceback|Error|SAT!|worker done|Killed' $f | tail -n +$(( ${seen[$f]:-0} + 1 )) | head -5 | sed "s|^|$(basename $f): |"; seen[$f]=$c; fi
  done
  if grep -qE ' hits [1-9]| ok 0| res SAT|drat FAILED' $L/*.log; then echo "CRITICAL in log"; grep -E ' hits [1-9]| ok 0| res SAT|drat FAILED' $L/*.log | head -3; fi
  n=$((n+1))
  if [ $((n % 60)) -eq 0 ]; then echo "progress pp=$(cat $L/pp_DxD_w*.log | wc -l)/694 mB=$(cat $L/mB_w*.log | wc -l)/2211 two=$(cat $L/two_w*.log | wc -l)/40281 procs=$(pgrep -fc 'python3 (pp_full|mB_full|two_full)')"; fi
  sleep 20
done
