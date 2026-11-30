# Label-free formulation (same-colour relation y on pairs of positions in distinct rows & cols, with intercalate identification
# y[(i,j),(k,l)] = y[(i,l),(k,j)]), transitivity, row/col exclusivity, class count <= n via first-occurrence vars,
# signs via conditional XOR (cryptominisat).  Normal form: most frequent class on (i,i), i<diag.
# usage: rel_sat.py r s n timelimit [diag=t] [cnf=file (dump DIMACS w/ xor as CNF instead of solving)]
import sys, itertools, time, math
sys.path.insert(0,'.')
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from verify import verify
r,s,n=map(int,sys.argv[1:4]); tl=float(sys.argv[4])
opts=dict(o.split('=') for o in sys.argv[5:])
diag=int(opts.get('diag',math.ceil(r*s/n)))
pool=IDPool(); cl=[]; xors=[]
def Y(p,q):
    (i,j),(k,l)=p,q
    if i==k or j==l: return None
    if i>k: i,j,k,l=k,l,i,j
    return pool.id(('y',i,k,min(j,l),max(j,l)))
S=lambda i,j: pool.id(('s',i,j))
P=[(i,j) for i in range(r) for j in range(s)]
for i,k in itertools.combinations(range(r),2):
    for j,l in itertools.combinations(range(s),2):
        y=Y((i,j),(k,l))
        vs=[S(i,j),S(k,l),S(i,l),S(k,j)]
        d=pool.id(('d',i,k,j,l)); cl.append([-y,-d]); xors.append((vs+[d],True))
# transitivity & exclusivity
for a,b,c in itertools.combinations(P,3):
    yab,ybc,yac=Y(a,b),Y(b,c),Y(a,c)
    lst=[(yab,ybc,yac),(yab,yac,ybc),(yac,ybc,yab)]
    for u,v,w in lst:
        if u is None or v is None: continue
        if w is None: cl.append([-u,-v])
        else: cl.append([-u,-v,w])
F=[]
for idx,p in enumerate(P):
    f=pool.id(('f',p)); F.append(f)
    prev=[Y(q,p) for q in P[:idx] if Y(q,p) is not None]
    cl.append([f]+prev); cl += [[-f,-x] for x in prev]
cl += CardEnc.atmost(F,n,vpool=pool,encoding=EncType.totalizer).clauses
for i,k in itertools.combinations(range(min(diag,r,s)),2): cl.append([Y((i,i),(k,k))])
if opts.get('viol')=='1':
    cl += [[Y((0,0),(1,1))],[Y((2,0),(3,1))],[Y((0,2),(1,3))],[-Y((2,2),(3,3))]]
for j in range(s): cl.append([-S(0,j)])
for i in range(r): cl.append([-S(i,0)])
print('rel',(r,s,n),'diag',diag,'vars',pool.top,'clauses',len(cl),'xors',len(xors),flush=True)
import pycryptosat
sol=pycryptosat.Solver(threads=1,time_limit=tl)
sol.add_clauses(cl)
for vs,rhs in xors: sol.add_xor_clause(vs,rhs)
t0=time.time(); res,model=sol.solve()
print('result',res,'time %.1f'%(time.time()-t0),flush=True)
if res:
    # recover classes
    lab={}; M=[[0]*s for _ in range(r)]
    for idx,p in enumerate(P):
        cls=None
        for q in P[:idx]:
            y=Y(q,p)
            if y is not None and model[y]: cls=lab[q]; break
        if cls is None: cls=len(set(lab.values()))+1
        lab[p]=cls
    M=[[(-1 if model[S(i,j)] else 1)*lab[(i,j)] for j in range(s)] for i in range(r)]
    for row in M: print(' '.join('%3d'%v for v in row))
    print('verify',verify(M,n)[:2])
