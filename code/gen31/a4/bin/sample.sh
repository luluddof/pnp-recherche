cd /tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/a4/bin
for d in 1 2 3 4 5; do for prog in gen_sat; do
  if [ $prog = gen_sat ]; then args="10 16 28 cms 100 diag=$d"; else args="10 16 28 100 diag=$d"; fi
  OMP_NUM_THREADS=1 timeout 110 python3 $prog.py $args > ../samp_${prog}_$d.txt 2>&1
  python3 - ../samp_${prog}_$d.txt <<'PY'
import sys; sys.path.insert(0,'.')
from graded_test import is_graded; from ext import extensions
L=[l for l in open(sys.argv[1]) if l.strip() and all(t.lstrip('-').isdigit() for t in l.split()) and len(l.split())==16]
if len(L)==10:
    M=[list(map(int,l.split())) for l in L]; C=[[abs(v) for v in r] for r in M]
    print(sys.argv[1],'graded',is_graded(C),'ext28',len(extensions(C,0)))
else: print(sys.argv[1],'no solution')
PY
done; done
