# Group-graded ansatz: A,B subsets of Z_2^m, colour(a,b)=a^b, free signs sigma(x,y) on Z_2^m x Z_2^m.
# usage: gg_sat.py m r s n Ztype(none|R4|R3a|R3b) timelimit solver
import sys, itertools, time, threading
sys.path.insert(0,'.')
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from core import *; from verify import verify
m,r,s,n=map(int,sys.argv[1:5]); zt=sys.argv[5]; tl=float(sys.argv[6]); sname=sys.argv[7] if len(sys.argv)>7 else 'cadical195'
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
Zs={'R4':[1,2,4,8],'R3a':[1,2,4,3],'R3b':[1,2,4,7],'none':[],'I3':[1,2,4],'P3':[1,2,3],'I2':[1,2],'I1':[1]}[zt]
for z in Zs: cl.append([-c(z)])
if 'basisA' in sys.argv[8:]:
    for t in range(m): cl.append([a(1<<t)])

nq=0
for x,z in itertools.combinations(range(N),2):
    d=x^z
    for y in range(N):
        t=y^d
        if t<=y: continue
        nq+=1
        g=[-a(x),-a(z),-b(y),-b(t)]
        vs=[sg(x,y),sg(z,t),sg(x,t),sg(z,y)]
        for bits in itertools.product([0,1],repeat=4):
            if sum(bits)%2==0: cl.append(g+[(-v if bb else v) for v,bb in zip(vs,bits)])
print('m',m,(r,s,n),zt,'vars',pool.top,'clauses',len(cl),'quads',nq,flush=True)
sol=Solver(name=sname,bootstrap_with=cl)
t0=time.time()
if False:
    tm=threading.Timer(tl,lambda: sol.interrupt()); tm.start(); res=sol.solve_limited(expect_interrupt=True); tm.cancel()
else:
    res=sol.solve()
print('result',res,'time %.1f'%(time.time()-t0),flush=True)
if res:
    mod=set(l for l in sol.get_model() if l>0)
    A=[x for x in range(N) if a(x) in mod]; B=[y for y in range(N) if b(y) in mod]
    print('A',A,'B',B,'|A+B|',len(set(x^y for x in A for y in B)))
    S=sign_matrix(graded(A,B)); print('linear-sign check',S is not None)
    if S: print('verify',verify(S)[:2])
