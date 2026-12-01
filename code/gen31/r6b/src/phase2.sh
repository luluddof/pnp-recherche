#!/bin/bash
# G31-R6b phase 2 (run by chain.sh mB after mB_full finishes, or by resume.sh): stop static-split part-3 workers, write the
# fixed rebalanced assignment part3.pkl (once), start 3 part-3 workers on it (each first re-runs pp/mB no-op checks).
S=/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/r6b
while pgrep -f 'pp_full.py' > /dev/null; do sleep 30; done
pkill -f 'two_full.py'; while pgrep -f 'two_full.py' > /dev/null; do sleep 2; done
for f in $S/logs/*.log; do [ -s "$f" ] && [ "$(tail -c1 "$f" | od -An -c | tr -d ' ')" != '\n' ] && sed -i '$ d' "$f"; done
cd $S/src && python3 mkpart.py >> $S/logs/phase2.out 2>&1 || exit 1
for w in 0 1 2; do setsid nohup $S/src/chain.sh p$w > /dev/null 2>&1 < /dev/null & done
