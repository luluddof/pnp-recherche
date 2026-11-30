#!/bin/bash
# Launch (or resume) the 2 DRAT workers detached, nice 19. Resumable: workers skip ids already VERIFIED/TRIVIAL in log_w*.txt.
O=/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/a3c
SRC=/home/user/pnp-recherche/code/gen31/a3c/src
W=${W:-2}
cd $SRC
for w in $(seq 0 $((W-1))); do
  if pgrep -f "two_drat.py run $O $W $w\$" >/dev/null; then echo "worker $w already running"; continue; fi
  rm -f $O/worker$w.finished
  OMP_NUM_THREADS=1 setsid nohup nice -n 19 python3 $SRC/two_drat.py run $O $W $w >> $O/worker$w.out 2>&1 < /dev/null &
  echo "started worker $w pid $!"
done
