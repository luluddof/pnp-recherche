# enumerate all graded (A,B) in Z_2^m of type (r,s,<=n) with given Z (missing colours) and test general column extensions
# usage: gg_enum.py m r s n Ztype maxsol
import sys, itertools, time, json
sys.path.insert(0,'.')
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from core import *; from ext import extensions
m,r,s,n=map(int,sys.argv[1:5]); zt=sys.argv[5]; maxsol=int(sys.argv[6])
N=1<<m; pool=IDPool()
a=lambda x: pool.id(('a',x)); b=lambda y: pool.id(('b',y)); c=lambda w: pool.id(('c',w)); sg=lambda x,y: pool.id(('s',x,y))
for x in range(N): a(x); b(x); c(x)
cl=[]
cl+=CardEnc.equals([a(x) for x in range(N)],r,vpool=pool,encoding=EncType.totalizer).clauses
cl+=CardEnc.equals([b(x) for x in range(N)],s,vpool=pool,encoding=EncType.totalizer).clauses
cl+=CardEnc.atmost([c(x) for x in range(N)],n,vpool=pool,encoding=EncType.totalizer).clauses
for x in range(N):
    for y in range(N): cl.append([-a(x),-b(y),c(x^y)])
cl+=[[a(0)],[b(0)]]
for y in range(N): cl.append([-sg(0,y)])
for x in range(N): cl.append([-sg(x,0)])
Zs={'R4':[1,2,4,8],'R3a':[1,2,4,3],'R3b':[1,2,4,7],'none':[]}[zt]
for z in Zs: cl.append([-c(z)])
for x,z in itertools.combinations(range(N),2):
    d=x^z
    for y in range(N):
        t=y^d
        if t<=y: continue
        g=[-a(x),-a(z),-b(y),-b(t)]
        vs=[sg(x,y),sg(z,t),sg(x,t),sg(z,y)]
        for bits in itertools.product([0,1],repeat=4):
            if sum(bits)%2==0: cl.append(g+[(-v if bb else v) for v,bb in zip(vs,bits)])
sol=Solver(name='cadical195',bootstrap_with=cl)
cnt=0; t0=time.time(); stats={}
sols=[]
while cnt<maxsol and sol.solve():
    mod=set(l for l in sol.get_model() if l>0)
    A=[x for x in range(N) if a(x) in mod]; B=[y for y in range(N) if b(y) in mod]
    C=graded(A,B); assert sign_matrix(C) is not None
    k=len(set(x^y for x in A for y in B))
    e0=len(extensions(C,0)); e1=len(extensions(C,1))
    stats[(k,e0,e1)]=stats.get((k,e0,e1),0)+1
    sols.append((A,B))
    cnt+=1
    sol.add_clause([-a(x) for x in A]+[-b(y) for y in B])
print(zt,'solutions',cnt,'exhausted' if cnt<maxsol else 'CAPPED','time %.1f'%(time.time()-t0),'stats (ncol,ext28,ext29):count',stats,flush=True)
json.dump(sols,open('../enum_%d_%d_%d_%d_%s.json'%(m,r,s,n,zt),'w'))
