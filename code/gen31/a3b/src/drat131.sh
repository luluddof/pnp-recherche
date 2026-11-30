#!/bin/bash
cd /tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/a3b
for r in 7 8 9 10 6 1 3 4 5 0 2; do
  [ -f proofs/bad131_rep$r.check ] && grep -q VERIFIED proofs/bad131_rep$r.check && continue
  timeout 1100 nice -n 5 /tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/a3b/../../gen24/g24d/ext/cadical/build/cadical -q cnf/bad131_rep${r}_final.cnf proofs/bad131_rep$r.drat > proofs/bad131_rep$r.out 2>&1
  timeout 1100 nice -n 5 /tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/a3b/../a7/bin/drat-trim cnf/bad131_rep${r}_final.cnf proofs/bad131_rep$r.drat -t 1000 > proofs/bad131_rep$r.check 2>&1
  echo rep $r $(grep '^s ' proofs/bad131_rep$r.out) $(grep '^s ' proofs/bad131_rep$r.check) $(du -h proofs/bad131_rep$r.drat|cut -f1)
  rm -f proofs/bad131_rep$r.drat
done
