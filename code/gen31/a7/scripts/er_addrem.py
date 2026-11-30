# Search: (ER_q minus k vertices) plus added edges (no orig edge removed among kept), C4-free, min deg >= d, on N vertices
import sys, itertools, time
from graphs import er, hs, check
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from pysat.solvers import Solver
q=int(sys.argv[1]); N=int(sys.argv[2]); d=int(sys.argv[3]); solver=sys.argv[4] if len(sys.argv)>4 else 'cadical195'
base='er'; R=int(sys.argv[5])
if base=='er': adj,ab=er(q)
else: adj=hs()
n=len(adj); k=n-N
pool=IDPool(); x=[pool.id(('x',i)) for i in range(n)]
z={}
for a,b in itertools.combinations(range(n),2): z[a,b]=pool.id(('z',a,b))
def Z(a,b): return z[(a,b) if a<b else (b,a)]
cls=CardEnc.equals(lits=x,bound=k,vpool=pool,encoding=EncType.totalizer).clauses
for (a,b),v in z.items():
    cls.append([-v,-x[a]]); cls.append([-v,-x[b]])
# C4-free: for every pair a,b at most one common neighbour c
for a,b in itertools.combinations(range(n),2):
    t=[]
    for c in range(n):
        if c in (a,b): continue
        p=pool.id(('p',a,b,c)); t.append(p)
        cls.append([-Z(a,c),-Z(b,c),p])
    cls+=CardEnc.atmost(lits=t,bound=1,vpool=pool,encoding=EncType.seqcounter).clauses
for v in range(n):
    c=CardEnc.atleast(lits=[Z(v,u) for u in range(n) if u!=v],bound=d,vpool=pool,encoding=EncType.seqcounter).clauses
    cls+=[cl+[x[v]] for cl in c]
rem=[]
for (a,b),v in z.items():
    if b in adj[a]:
        r_=pool.id(('r',a,b)); rem.append(r_); cls.append([v,x[a],x[b],r_])
cls+=CardEnc.atmost(lits=rem,bound=R,vpool=pool,encoding=EncType.totalizer).clauses
print('vars',pool.top,'clauses',len(cls),flush=True)
t0=time.time()
with Solver(name=solver,bootstrap_with=cls) as s:
    # phase hint: no added edges
    r=s.solve()
    print('result',r,'time %.1f'%(time.time()-t0))
    if r:
        m=set(l for l in s.get_model() if l>0)
        keep=[i for i in range(n) if x[i] not in m]
        G=[set() for _ in range(n)]
        added=0
        for (a,b),v in z.items():
            if v in m: G[a].add(b); G[b].add(a); added+= (b not in adj[a])
        print('keep',keep,'added edges',added,'check',check(G,keep))
        with open('../sol_er%d_%d_%d_R%d.txt'%(q,N,d,R),'w') as f:
            f.write('\n'.join('%d %d'%(a,b) for (a,b),v in z.items() if v in m)+'\n')
