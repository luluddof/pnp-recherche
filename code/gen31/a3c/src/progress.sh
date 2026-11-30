#!/bin/bash
# Progress of the DRAT run: counts per result, timing, running workers, STOP file.
O=/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/a3c
cat $O/log_w*.txt 2>/dev/null | awk '
 {id[$1]=1; if($9=="VERIFIED"){v[$1]=1; ts+=$8; tc+=$10} else if($7=="TRIVIAL"){tr[$1]=1} else {bad[$1]=$0}}
 END{nv=length(v); printf "VERIFIED %d  TRIVIAL %d  other(SAT/fail) %d  of 40281  (remaining %d)\n", nv, length(tr), length(bad), 40281-nv-length(tr);
     if(nv) printf "solver wall-s %.0f  drat-trim wall-s %.0f  mean per inst %.2f s\n", ts, tc, (ts+tc)/nv;
     for(k in bad) print "NON-VERIFIED:", bad[k]}'
echo "workers running: $(pgrep -f 'two_drat.py run' | wc -l)"; ls $O/worker*.finished 2>/dev/null
[ -f $O/STOP ] && { echo "STOP FILE:"; cat $O/STOP; }
tail -n1 -q $O/log_w*.txt 2>/dev/null
