#!/bin/bash
# chain of chunks for (132, max131) full pair check; resumable: skips chunks whose done-marker exists
cd "$(dirname "$0")"
for s in $(seq 0 250 2200); do
  e=$((s+250)); [ -f ../res/dist_done_$s ] && continue
  OMP_NUM_THREADS=1 nice -n 5 timeout 1150 python3 dist3.py ../max131_all.pkl $s $e 23 22 ../res/dist131_$s.txt && touch ../res/dist_done_$s
done
