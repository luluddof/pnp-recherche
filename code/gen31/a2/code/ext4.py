# insert k free vertices into a fixed base colouring given as label word (C5 letters A-E, block letters X,Y.. = blue clique red to others)
import sys, itertools
from ram import Enc, add_blue_AP, add_red_K, add_red_MC
from pysat.solvers import Solver
from check import valid
ADJ={('A','B'),('B','C'),('C','D'),('D','E'),('E','A')}
def blue_lab(p,q):
    if p==q: return True
    if p in 'ABCDE' and q in 'ABCDE': return (p,q) in ADJ or (q,p) in ADJ
    return False
rk=sys.argv[1]; a=int(sys.argv[2]); b=int(sys.argv[3]); w=sys.argv[4]; k=int(sys.argv[5]); lim=int(sys.argv[6]) if len(sys.argv)>6 else 3
N0=len(w); n=N0+k; found=0
for pos in itertools.combinations(range(n),k):
    old=[v for v in range(n) if v not in pos]
    e=Enc(n); add_blue_AP(e,b); (add_red_K if rk=='K' else add_red_MC)(e,a)
    for p,q in itertools.combinations(range(N0),2):
        x=e.X(old[p],old[q]); e.cls.append([-x] if blue_lab(w[p],w[q]) else [x])
    with Solver(name='cadical195',bootstrap_with=e.cls) as s:
        if s.solve():
            M=set(l for l in s.get_model() if l>0); col={kk:(1 if v in M else 0) for kk,v in e.x.items()}
            found+=1; print('SAT pos',pos,valid(col,n,(rk,a),b),flush=True)
            for v in pos: print('  new vertex',v,'blue to', ''.join(w[old.index(u)] if u in old else '*' for u in range(n) if u!=v and col[(min(u,v),max(u,v))]==0))
            if found>=lim: break
print('done',found)
