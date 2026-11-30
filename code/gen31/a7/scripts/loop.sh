#!/bin/bash
cd /tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/a7/scripts
for k in $(seq 1 12); do
  SKIP2=1 BUDGET=520 nice -n 19 env OMP_NUM_THREADS=1 timeout 580 python3 cubes.py 8 0 tri >> ../loop_d8.out 2>&1
  n=$(grep -c '^{' ../cubes_d8_tri_v2.log); s=$(grep -c '^START' ../cubes_d8_tri_v2.log)
  echo "chunk $k done: finished=$n started=$s $(date -u +%H:%M)" >> ../loop_d8.out
  grep -q SOLUTION ../loop_d8.out && break
  grep -q "processed until 6660" ../loop_d8.out && break
done
echo LOOP_END >> ../loop_d8.out
