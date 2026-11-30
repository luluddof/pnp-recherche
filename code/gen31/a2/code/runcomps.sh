#!/bin/bash
# usage: runcomps.sh rk a b compsfile per_timeout
end=$((SECONDS+800))
while read c; do
  [ $SECONDS -gt $end ] && { echo "global time limit"; break; }
  out=$(OMP_NUM_THREADS=1 timeout $5 python3 fixparts.py $1 $2 $3 $c 2>&1 | head -2)
  if [ -z "$out" ]; then echo "TIMEOUT $c"; elif echo "$out" | grep -q True; then echo "$out"; echo "FOUND $c"; break; fi
done < $4
echo done
