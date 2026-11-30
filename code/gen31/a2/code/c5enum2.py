# enumerate C5-blowup words with <=K runs (blue labels), canonical up to dihedral relabel; print in ABCDE normal form
import sys, itertools
from apdp import longest_ap
from ram import Enc, add_blue_AP
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
b=int(sys.argv[1]); n=int(sys.argv[2]); K=int(sys.argv[3]); lim=int(sys.argv[4]) if len(sys.argv)>4 else 200
m=5
e=Enc(n); add_blue_AP(e,b)
c=[[e.new() for k in range(m)] for v in range(n)]
for v in range(n):
    e.cls.append(c[v])
    for k1 in range(m):
        for k2 in range(k1+1,m): e.cls.append([-c[v][k1],-c[v][k2]])
for i in range(n):
    for j in range(i+1,n):
        x=e.X(i,j)
        for k1 in range(m):
            for k2 in range(m):
                red = (k1-k2)%m in (2,3)
                e.cls.append([-c[i][k1],-c[j][k2], x if red else -x])
same=[e.new() for v in range(n-1)]
for v in range(n-1):
    for k in range(m): e.cls.append([-same[v],-c[v][k],c[v+1][k]])
card=CardEnc.atmost(lits=[-s for s in same],bound=K-1,top_id=e.nv,encoding=EncType.seqcounter)
syms=[(s,o) for s in (1,-1) for o in range(5)]
def norm(w):
    # map to ABCDE: find deficient pair (sizes) ; label so that A,B deficient pair, cycle A-B-C-D-E
    sz=[w.count(k) for k in range(5)]
    best=None
    for s,o in syms:
        w2=tuple((s*k+o)%5 for k in w)
        sz2=[w2.count(k) for k in range(5)]
        key=(sz2[0]+sz2[1], w2)  # want pair (0,1) minimal sum
        if best is None or key<best: best=key
    return best[1]
res=set()
with Solver(name='cadical195',bootstrap_with=e.cls+card.clauses) as s:
    while len(res)<lim and s.solve():
        M=set(l for l in s.get_model() if l>0)
        w=tuple(next(k for k in range(m) if c[v][k] in M) for v in range(n))
        res.add(norm(w))
        for sg,o in syms:
            w2=[(sg*k+o)%5 for k in w]
            s.add_clause([-c[v][w2[v]] for v in range(n)])
for w in sorted(res):
    assert longest_ap(n,lambda i,j: (w[i]-w[j])%5 in (0,1,4))<b
    print(''.join('ABCDE'[k] for k in w), [w.count(k) for k in range(5)])
print('count',len(res))
