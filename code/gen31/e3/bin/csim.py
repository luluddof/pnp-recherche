# calibration only: consistently signed intercalate matrix (r,s,n) via SAT (pysat cadical195), time-limited
import sys, itertools, time, threading
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
r,s,n,tl=map(int,sys.argv[1:5])
pool=IDPool(); X=lambda i,j,c: pool.id(('x',i,j,c)); S=lambda i,j: pool.id(('s',i,j))
cl=[]
for i in range(r):
    for j in range(s):
        lits=[X(i,j,c) for c in range(n)]
        cl += CardEnc.equals(lits,1,vpool=pool,encoding=EncType.seqcounter).clauses
for c in range(n):
    for i in range(r):
        cl += CardEnc.atmost([X(i,j,c) for j in range(s)],1,vpool=pool,encoding=EncType.seqcounter).clauses
    for j in range(s):
        cl += CardEnc.atmost([X(i,j,c) for i in range(r)],1,vpool=pool,encoding=EncType.seqcounter).clauses
def Y(a,b):
    a,b=min(a,b),max(a,b); key=('y',a,b)
    new = key not in pool.obj2id
    v=pool.id(key)
    if new:
        (i,j),(k,l)=a,b
        for c in range(n):
            cl.append([v,-X(i,j,c),-X(k,l,c)]); cl.append([-v,-X(i,j,c),X(k,l,c)])
    return v
for i,k in itertools.combinations(range(r),2):
    for j,l in itertools.combinations(range(s),2):
        y1=Y((i,j),(k,l)); y2=Y((i,l),(k,j))
        cl += [[-y1,y2],[y1,-y2]]
        vs=[S(i,j),S(k,l),S(i,l),S(k,j)]
        for bits in itertools.product([0,1],repeat=4):
            if sum(bits)%2==0:  # forbid even parity of 'negative' signs when y1
                cl.append([-y1]+[(-v if b else v) for v,b in zip(vs,bits)])
# symmetry breaking (WLOG): first row colors 0..s-1, signs of first row and first column positive
for j in range(s): cl.append([X(0,j,j)])
for j in range(s): cl.append([-S(0,j)])
for i in range(r): cl.append([-S(i,0)])
print('vars',pool.top,'clauses',len(cl),flush=True)
sol=Solver(name='cadical195',bootstrap_with=cl)
t=threading.Timer(tl,lambda: sol.interrupt()); t.start(); t0=time.time()
res=sol.solve_limited(expect_interrupt=True); t.cancel()
print((r,s,n),'result',res,'time %.1f'%(time.time()-t0),flush=True)
if res:
    m=set(l for l in sol.get_model() if l>0)
    for i in range(r):
        print(' '.join(('-' if S(i,j) in m else '+')+str(next(c for c in range(n) if X(i,j,c) in m)+1) for j in range(s)))
sol.delete()
