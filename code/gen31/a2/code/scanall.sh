#!/bin/bash
# list all successful compositions with exactly k parts: scanall.sh rk a b n k per_timeout total
rk=$1; a=$2; b=$3; n=$4; k=$5; pt=$6; tot=$7
python3 - $n $((b-1)) $k > call_$$.txt <<'PY'
import sys
n,mx,k=map(int,sys.argv[1:])
def comps(n,k):
    if k==0:
        if n==0: yield ()
        return
    for s in range(1,mx+1):
        if 0<=n-s<=(k-1)*mx:
            for r in comps(n-s,k-1): yield (s,)+r
for c in comps(n,k): print(','.join(map(str,c)))
PY
end=$((SECONDS+tot)); cnt=0; to=0; ok=""
while read c; do
  [ $SECONDS -gt $end ] && { echo "time limit after $cnt"; break; }
  cnt=$((cnt+1))
  r=$(OMP_NUM_THREADS=1 timeout $pt python3 fixparts.py $rk $a $b $c 2>/dev/null | head -1)
  if [ -z "$r" ]; then to=$((to+1)); elif echo "$r" | grep -q " True "; then ok="$ok ($c)"; fi
done < call_$$.txt
rm -f call_$$.txt
echo "$rk$a AP$b n=$n k=$k tried $cnt timeouts $to SAT:$ok"
