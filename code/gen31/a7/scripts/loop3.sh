#!/bin/bash
cd /tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/a7/scripts
for k in $(seq 1 8); do
  LOGTAG=v3 MINS=${MINS:-4} BUDGET=300 nice -n 19 env OMP_NUM_THREADS=1 timeout 360 python3 cubes.py 8 0 tri >> ../loop3.out 2>&1
  echo "chunk $k: finished=$(grep -c '^{' ../cubes_d8_tri_v3.log) started=$(grep -c '^START' ../cubes_d8_tri_v3.log) $(date -u +%H:%M)" >> ../loop3.out
  grep -q SOLUTION ../loop3.out && break
  grep -q "processed until 6660" ../loop3.out && break
done
echo LOOP_END >> ../loop3.out
