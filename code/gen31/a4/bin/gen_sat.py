# General signed intercalate matrix search (r,s,n). One-hot colours, same-colour vars y, intercalate y-symmetry,
# signs via conditional XOR (cryptominisat Gauss) or CNF (cadical).  Lynn normal form + optional Lit-based redundant constraints.
# usage: gen_sat.py r s n solver(cms|cadical195|kissat404) timelimit [opts...]
#  opts: diag=t (colour 0 on (i,i), i<t; default ceil(rs/n)), mincol=k (each colour in >=k columns), minfreq=k, allcol (every colour used)
import sys, itertools, time, threading, math
sys.path.insert(0,'.')
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from verify import verify
r,s,n=map(int,sys.argv[1:4]); sname=sys.argv[4]; tl=float(sys.argv[5])
opts=dict(o.split('=') if '=' in o else (o,'1') for o in sys.argv[6:])
diag=int(opts.get('diag',math.ceil(r*s/n)))
pool=IDPool(); X=lambda i,j,c: pool.id(('x',i,j,c)); S=lambda i,j: pool.id(('s',i,j))
for i in range(r):
    for j in range(s):
        for c in range(n): X(i,j,c)
for i in range(r):
    for j in range(s): S(i,j)
cl=[]; xors=[]
for i in range(r):
    for j in range(s):
        lits=[X(i,j,c) for c in range(n)]
        cl.append(lits); cl += [[-a,-b] for a,b in itertools.combinations(lits,2)]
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
            cl.append([v,-X(i,j,c),-X(k,l,c)]); cl.append([-v,-X(i,j,c),X(k,l,c)]); cl.append([-v,X(i,j,c),-X(k,l,c)])
    return v
cms = sname=='cms'
for i,k in itertools.combinations(range(r),2):
    for j,l in itertools.combinations(range(s),2):
        y1=Y((i,j),(k,l)); y2=Y((i,l),(k,j))
        cl += [[-y1,y2],[y1,-y2]]
        vs=[S(i,j),S(k,l),S(i,l),S(k,j)]
        if cms:
            d=pool.id(('d',i,k,j,l)); cl.append([-y1,-d]); xors.append((vs+[d],True))
        else:
            for bits in itertools.product([0,1],repeat=4):
                if sum(bits)%2==0: cl.append([-y1]+[(-v if b else v) for v,b in zip(vs,bits)])
# normal form (Lynn Prop 5.1): row 0 = colours 0..s-1 (+); colour 0 on (i,i) for i<diag, + sign
for j in range(s): cl.append([X(0,j,j)]); cl.append([-S(0,j)])
for i in range(1,min(diag,r,s)): cl.append([X(i,i,0)]); cl.append([-S(i,i)])
for i in range(min(diag,r,s),r): cl.append([-S(i,0)])   # free row flips for rows without diagonal normalisation
# redundant constraints from literature values
U=lambda c,j: pool.id(('u',c,j))
if 'mincol' in opts or 'allcol' in opts:
    for c in range(n):
        for j in range(s):
            u=U(c,j); col=[X(i,j,c) for i in range(r)]
            cl.append([-u]+col); cl += [[u,-x] for x in col]
    if 'allcol' in opts:
        for c in range(n): cl.append([U(c,j) for j in range(s)])
    if 'mincol' in opts:
        k=int(opts['mincol'])
        for c in range(n): cl += CardEnc.atleast([U(c,j) for j in range(s)],k,vpool=pool,encoding=EncType.seqcounter).clauses
print((r,s,n),sname,opts,'diag',diag,'vars',pool.top,'clauses',len(cl),'xors',len(xors),flush=True)
t0=time.time()
if cms:
    import pycryptosat
    sol=pycryptosat.Solver(threads=1,time_limit=tl)
    sol.add_clauses(cl)
    for vs,rhs in xors: sol.add_xor_clause(vs,rhs)
    res,model=sol.solve()
    if res: mod=set(v for v in range(1,len(model)) if model[v])
else:
    from pysat.solvers import Solver
    sol=Solver(name=sname,bootstrap_with=cl)
    if False:
        tm=threading.Timer(tl,lambda: sol.interrupt()); tm.start(); res=sol.solve_limited(expect_interrupt=True); tm.cancel()
    else: res=sol.solve()
    if res: mod=set(l for l in sol.get_model() if l>0)
print('result',res,'time %.1f'%(time.time()-t0),flush=True)
if res:
    M=[[(-1 if S(i,j) in mod else 1)*(next(c for c in range(n) if X(i,j,c) in mod)+1) for j in range(s)] for i in range(r)]
    for row in M: print(' '.join('%3d'%v for v in row))
    print('verify',verify(M,n)[:2])
