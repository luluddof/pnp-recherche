#!/bin/bash
# scanf.sh rk a b compsfile per_timeout total
rk=$1; a=$2; b=$3; f=$4; pt=$5; tot=$6
end=$((SECONDS+tot)); cnt=0; to=0
while read c; do
  [ $SECONDS -gt $end ] && { echo "global time limit after $cnt comps ($to timeouts)"; exit 0; }
  cnt=$((cnt+1))
  OMP_NUM_THREADS=1 timeout $pt python3 fixparts.py $rk $a $b $c > scanf_tmp_$$.out 2>&1
  if [ ! -s scanf_tmp_$$.out ]; then to=$((to+1)); elif grep -q " True " scanf_tmp_$$.out; then head -2 scanf_tmp_$$.out; echo "FOUND $c after $cnt"; rm -f scanf_tmp_$$.out; exit 0; fi
done < $f
rm -f scanf_tmp_$$.out; echo "none found ($cnt tried, $to timeouts)"
