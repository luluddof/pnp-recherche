# usage: scan3.sh d r s hi lo [hurw]
d=$1; r=$2; s=$3; n=$4; lo=$5; opt=$6
while [ $n -ge $lo ]; do
  out=$(OMP_NUM_THREADS=1 timeout 120 python3 lmo_sat.py $d $r $s $n $opt 2>&1)
  echo "$out" | tr '\n' ' ' | cut -c1-400; echo
  echo "$out" | grep -q "result True" || break
  k=$(echo "$out" | grep -o '|A+B| [0-9]*' | awk '{print $2}'); n=$((k-1))
done
