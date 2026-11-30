#!/bin/bash
# chain runner: $1 = chain file; each line = comma list of A orbit indices; skips ai already in two_main.log
cd "$(dirname "$0")"
while read line; do
  todo=$(python3 -c "
import sys
done={l.split()[0] for l in open('../res/two_main.log')}
print(','.join(a for a in '$line'.split(',') if a not in done))")
  [ -z "$todo" ] && continue
  OMP_NUM_THREADS=1 nice -n 5 timeout 1180 python3 q7two.py $todo 0 6 ../res/two_main 305 kmt >> ../res/two_run_$(basename $1).out 2>&1
done < $1
