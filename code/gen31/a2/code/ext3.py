# insert free vertices into the MC_a C_{2a-1} construction (fixed colouring) and test K_{a'}/AP_b via SAT
import sys, itertools
from ram import Enc, add_blue_AP, add_red_K, add_red_MC
from pysat.solvers import Solver
from cycfam2 import guessMC
from check import valid
rk=sys.argv[1]; a2=int(sys.argv[2]); b=int(sys.argv[3]); abase=int(sys.argv[4]); k=int(sys.argv[5])
w,m=guessMC(abase,b); N0=len(w); n=N0+k
def blue0(i,j): return (w[i]-w[j])%m in (0,1,m-1)
found=0
for pos in itertools.combinations(range(n),k):
    old=[v for v in range(n) if v not in pos]
    e=Enc(n); add_blue_AP(e,b); (add_red_K if rk=='K' else add_red_MC)(e,a2)
    for p,q in itertools.combinations(range(N0),2):
        x=e.X(old[p],old[q]); e.cls.append([-x] if blue0(p,q) else [x])
    with Solver(name='cadical195',bootstrap_with=e.cls) as s:
        if s.solve():
            M=set(l for l in s.get_model() if l>0); col={kk:(1 if v in M else 0) for kk,v in e.x.items()}
            print('SAT pos',pos,valid(col,n,(rk,a2),b),flush=True); found+=1
            if found>=3: break
print('done',found)
