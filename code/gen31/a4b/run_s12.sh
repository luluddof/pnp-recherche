#!/bin/bash
cd /tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/a4b
for p in $(seq 1 15); do s0=$(date +%s); timeout 880 nice -n 10 ./pext3 10 12 R3b col $p/16 16 17 1 | grep -v "^ *[0-9 ]*$" | grep -v "NONGRADED signable extension" | head -3; echo "rc ${PIPESTATUS[0]} time $(( $(date +%s) - s0 ))"; done
echo ALLDONE
