cd /tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/a4/bin
run(){ out=$(OMP_NUM_THREADS=1 timeout $1 python3 gg_sat.py ${@:2} 2>&1); echo "$*: $(echo "$out" | grep -v vars | tr '\n' ' ' | cut -c1-300)"; }
for s in 19 20; do run 150 5 10 $s 29 I3 140 cadical195; run 150 5 10 $s 29 P3 140 cadical195; run 150 6 10 $s 29 none 140 cadical195 basisA; done
for s in 17 18 19 20; do run 150 5 11 $s 31 I1 140 cadical195; run 150 6 11 $s 31 none 140 cadical195 basisA; done
run 150 5 11 17 30 I2 140 cadical195; run 150 6 11 17 30 none 140 cadical195 basisA
