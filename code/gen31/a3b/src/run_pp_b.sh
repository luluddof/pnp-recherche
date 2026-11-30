#!/bin/bash
cd "$(dirname "$0")"
for f in ../res/setD_b_0?; do
  b=$(basename $f); [ -f ../res/pp131_$b.pkl ] && continue
  OMP_NUM_THREADS=1 nice -n 5 timeout 1180 python3 pairs131.py ../res/setD.txt $f ../res/pp131_$b.pkl > ../res/pp131_$b.log 2>&1
done
