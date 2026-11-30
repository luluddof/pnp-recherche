#!/bin/bash
# usage: scan.sh rk a b n extra per_timeout total_seconds
rk=$1; a=$2; b=$3; n=$4; ex=$5; pt=$6; tot=$7
python3 gencomps.py $n $((b-1)) $ex > comps_${rk}${a}_${b}_${n}.txt
end=$((SECONDS+tot)); cnt=0; to=0
while read c; do
  [ $SECONDS -gt $end ] && { echo "global time limit after $cnt comps ($to timeouts)"; break; }
  cnt=$((cnt+1))
  OMP_NUM_THREADS=1 timeout $pt python3 fixparts.py $rk $a $b $c > scan_tmp_$$.out 2>&1
  if [ ! -s scan_tmp_$$.out ]; then to=$((to+1)); elif grep -q " True " scan_tmp_$$.out; then head -2 scan_tmp_$$.out; echo "FOUND $c after $cnt"; rm -f scan_tmp_$$.out; exit 0; fi
done < comps_${rk}${a}_${b}_${n}.txt
rm -f scan_tmp_$$.out
echo "none found ($cnt tried, $to timeouts)"
