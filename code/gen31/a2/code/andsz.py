# And(k) blow-up (k=a-1) with prescribed class sizes (t+1 for i%3==0 else t-1), free order; K_a vs AP_b, b=2t+1
import sys, itertools
from ram import Enc, add_blue_AP
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
from check import valid
a=int(sys.argv[1]); t=int(sys.argv[2]); b=2*t+1
k=a-1; m=3*k-1
sz=[(t+1) if i%3==0 else (t-1) for i in range(m)]; n=sum(sz)
def bl(p,q): return p==q or (abs(p-q))%3==1
e=Enc(n); add_blue_AP(e,b)
c=[[e.new() for _ in range(m)] for v in range(n)]
for v in range(n):
    e.cls.append(c[v])
    for p,q in itertools.combinations(range(m),2): e.cls.append([-c[v][p],-c[v][q]])
for p in range(m):
    cc=CardEnc.equals(lits=[c[v][p] for v in range(n)],bound=sz[p],top_id=e.nv,encoding=EncType.seqcounter)
    e.nv=max(e.nv,cc.nv); e.cls+=cc.clauses
for i,j in itertools.combinations(range(n),2):
    x=e.X(i,j)
    for p in range(m):
        for q in range(m):
            e.cls.append([-c[i][p],-c[j][q], -x if bl(p,q) else x])
with Solver(name='cadical195',bootstrap_with=e.cls) as s:
    r=s.solve(); print('K%d AP%d n=%d And(%d) sizes'%(a,b,n,k),sz,r,flush=True)
    if r:
        M=set(l for l in s.get_model() if l>0); col={kk:(1 if v in M else 0) for kk,v in e.x.items()}
        w=[next(p for p in range(m) if c[v][p] in M) for v in range(n)]
        print(valid(col,n,('K',a),b),'word',' '.join(map(str,w)))
