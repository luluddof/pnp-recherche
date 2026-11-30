# LMO/Yuzvinsky ansatz with the O_n twist f_O: (A,B) multiplicative iff no nonzero w with |w|=0 mod 4 lies in (A+A)∩(B+B).
# Sign-free SAT. usage: lmo_sat.py dim r s n [fixA=hurw]   ; verifies the resulting formula exactly with f_O signs.
import sys, itertools, time
sys.path.insert(0,'.')
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from core import *; from verify import verify
d,r,s,n=map(int,sys.argv[1:5]); opts=sys.argv[5:]
N=1<<d; pool=IDPool()
a=lambda x: pool.id(('a',x)); b=lambda y: pool.id(('b',y)); c=lambda w: pool.id(('c',w))
for x in range(N): a(x); b(x); c(x)
cl=[]
cl+=CardEnc.equals([a(x) for x in range(N)],r,vpool=pool,encoding=EncType.totalizer).clauses
cl+=CardEnc.equals([b(x) for x in range(N)],s,vpool=pool,encoding=EncType.totalizer).clauses
cl+=CardEnc.atmost([c(x) for x in range(N)],n,vpool=pool,encoding=EncType.totalizer).clauses
for x in range(N):
    for y in range(N): cl.append([-a(x),-b(y),c(x^y)])
for w in range(1,N):
    if popc(w)%4: continue
    pa=pool.id(('pa',w)); pb=pool.id(('pb',w)); cl.append([-pa,-pb])
    for x in range(N):
        if x<x^w: cl.append([-a(x),-a(x^w),pa]); cl.append([-b(x),-b(x^w),pb])
if 'hurw' in opts:
    e=[1<<i for i in range(d)]
    if d%4==1: H=e+[(N-1)^x for x in e]
    elif d%4 in (0,2): H=list(set(e+[e[0]^x for x in e]))
    else: H=[0,N-1]+e+[(N-1)^x for x in e]
    for x in range(N):
        if x not in H: cl.append([-a(x)])
sol=Solver(name='cadical195',bootstrap_with=cl); t0=time.time()
res=sol.solve(); print('lmo',d,(r,s,n),opts,'result',res,'time %.1f'%(time.time()-t0),flush=True)
if res:
    mod=set(l for l in sol.get_model() if l>0)
    A=[x for x in range(N) if a(x) in mod]; B=[y for y in range(N) if b(y) in mod]
    S=sorted(set(x^y for x in A for y in B)); lab={z:k+1 for k,z in enumerate(S)}
    M=[[(-1)**fO(x,y,d)*lab[x^y] for y in B] for x in A]
    print('A',A,'B',B,'|A+B|',len(S),'verify',verify(M)[:2],flush=True)
