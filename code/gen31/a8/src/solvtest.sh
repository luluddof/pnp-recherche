for s in kissat404 minisat22 glucose4; do
  echo "== $s $(date -u +%T)"
  OMP_NUM_THREADS=1 timeout 240 nice -n 19 python3 -u test28.py $s 2000 300 2>&1 | grep -E "^it|UNSAT|n=28"
done
echo DONE
