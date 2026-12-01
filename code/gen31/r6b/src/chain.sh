#!/bin/bash
# usage: chain.sh pp|mB|two0|p0|p1|p2   (all resumable; launched detached by resume.sh)
# phase 1: pp : pp_full.py 0 1, then two_full.py 1 3 1 ; mB : mB_full.py 0 1, then phase2.sh ; two0 : two_full.py 0 3 1
# phase 2 (part3.pkl exists): pW : two_full.py W 3 1 part3.pkl  (p0 first re-runs pp_full, p1 mB_full: no-ops when complete)
S=/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/r6b
cd $S/src; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
L=$S/logs
case $1 in
 pp)  nice -n 19 python3 pp_full.py 0 1 >> $L/pp_DxD_w0.out 2>&1 && nice -n 19 python3 two_full.py 1 3 1 >> $L/two_w1.out 2>&1 ;;
 mB)  nice -n 19 python3 mB_full.py 0 1 >> $L/mB_w0.out 2>&1 && $S/src/phase2.sh ;;
 two0) nice -n 19 python3 two_full.py 0 3 1 >> $L/two_w0.out 2>&1 ;;
 p0) nice -n 19 python3 pp_full.py 0 1 >> $L/pp_DxD_w0.out 2>&1 && nice -n 19 python3 two_full.py 0 3 1 $S/part3.pkl >> $L/two_w0.out 2>&1 ;;
 p1) nice -n 19 python3 mB_full.py 0 1 >> $L/mB_w0.out 2>&1 && nice -n 19 python3 two_full.py 1 3 1 $S/part3.pkl >> $L/two_w1.out 2>&1 ;;
 p2) nice -n 19 python3 two_full.py 2 3 1 $S/part3.pkl >> $L/two_w2.out 2>&1 ;;
esac
