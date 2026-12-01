#!/bin/bash
# G31-R6b: (re)start everything after a restart. Safe from any state. Refuses if workers are already running.
S=/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/r6b
if pgrep -f 'pp_full.py|mB_full.py|two_full.py|chain.sh|phase2.sh' > /dev/null; then echo 'already running'; exit 1; fi
# drop a truncated last line (no trailing newline) from any log
for f in $S/logs/*.log; do [ -s "$f" ] && [ "$(tail -c1 "$f" | od -An -c | tr -d ' ')" != '\n' ] && { echo "truncating partial last line of $f"; sed -i '$ d' "$f"; }; done
if [ -f $S/part3.pkl ]; then J="p0 p1 p2"; else J="pp mB two0"; fi
for j in $J; do setsid nohup $S/src/chain.sh $j > /dev/null 2>&1 < /dev/null & done
echo started $J
