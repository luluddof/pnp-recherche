# SAT: blow-up of Andrasfai graph And(k) (blue; Z_{3k-1}, i~j iff j-i = 1 mod 3), arbitrary word; red = complement (K_{k+1}-free)
import sys, itertools
from ram import Enc, add_blue_AP, show
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
from check import valid
a=int(sys.argv[1]); b=int(sys.argv[2]); n=int(sys.argv[3]); K=int(sys.argv[4]) if len(sys.argv)>4 else 10**6
k=a-1; m=3*k-1
def blue_cls(p,q): return p==q or ((q-p)%m)%3==1 or ((p-q)%m)%3==1
e=Enc(n); add_blue_AP(e,b)
c=[[e.new() for _ in range(m)] for v in range(n)]
for v in range(n):
    e.cls.append(c[v])
    for k1,k2 in itertools.combinations(range(m),2): e.cls.append([-c[v][k1],-c[v][k2]])
for i,j in itertools.combinations(range(n),2):
    x=e.X(i,j)
    for p in range(m):
        for q in range(m):
            e.cls.append([-c[i][p],-c[j][q], -x if blue_cls(p,q) else x])
e.cls.append([c[0][0]])
same=[e.new() for v in range(n-1)]
for v in range(n-1):
    for p in range(m): e.cls.append([-same[v],-c[v][p],c[v+1][p]])
extra=[]
if K<n: extra=CardEnc.atmost(lits=[-s for s in same],bound=K-1,top_id=e.nv,encoding=EncType.seqcounter).clauses
with Solver(name='cadical195',bootstrap_with=e.cls+extra) as s:
    r=s.solve(); print('K%d AP%d n=%d And(%d) runs<=%s'%(a,b,n,k,K),r,flush=True)
    if r:
        M=set(l for l in s.get_model() if l>0)
        col={kk:(1 if v in M else 0) for kk,v in e.x.items()}
        w=[next(p for p in range(m) if c[v][p] in M) for v in range(n)]
        print(valid(col,n,('K',a),b)); print('word',' '.join(map(str,w)))
        print('sizes',[w.count(p) for p in range(m)])
