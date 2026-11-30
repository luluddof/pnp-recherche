# G31-A4b: SAT search for a NON-GRADED signed intercalate (r,s,n) matrix.
# Label-free: y[q] for each quadrangle q={i,k}x{j,l}: True iff intercalate (C(i,j)=C(k,l) and C(i,l)=C(k,j)).
# Same-colour relation between positions p=(i,j), p'=(k,l) (i!=k, j!=l) is y[{i,k}x{j,l}] with the diagonal given by the pair
# -> careful: y[q] means BOTH diagonals are same-colour pairs. Transitivity on same-colour pairs.
# Non-gradedness witness (complete): exists subset Z of intercalate quadrangles with sum of vectors e_i+e_k+f_j+f_l = target t,
# t = (rows T, cols U), |T| in {0,2}, |U| in {0,2}, not both empty; if |T|=|U|=2, the quadrangle T x U is NOT intercalate.
# Signs: per intercalate quadrangle, xor of 4 sign bits = 1 (cms native xor, via d-var trick).
# opts: diag=t (positions (i,i), i<t, same colour), nowit (no witness: plain search), minocc (every colour >=2 columns),
#       nik=k (every row pair has >= k intercalate column pairs), case=22|20|02 (restrict witness type), tl=seconds
import sys, itertools, time, math
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
r,s,n=map(int,sys.argv[1:4])
opts=dict(o.split('=') if '=' in o else (o,'1') for o in sys.argv[4:])
tl=float(opts.get('tl',600)); diag=int(opts.get('diag',math.ceil(r*s/n)))
pool=IDPool(); cl=[]; xors=[]
def Q(i,k,j,l):
    if i>k: i,k=k,i
    if j>l: j,l=l,j
    return pool.id(('q',i,k,j,l))
S=lambda i,j: pool.id(('s',i,j))
P=[(i,j) for i in range(r) for j in range(s)]
def same(p,q):
    (i,j),(k,l)=p,q
    if i==k or j==l: return None
    return Q(i,k,j,l)
RP=list(itertools.combinations(range(r),2)); CP=list(itertools.combinations(range(s),2))
for (i,k) in RP:
    for (j,l) in CP:
        y=Q(i,k,j,l)
        d=pool.id(('d',i,k,j,l)); cl.append([-y,-d]); xors.append(([S(i,j),S(k,l),S(i,l),S(k,j),d],True))
# transitivity of same-colour relation; positions in same row/col never same colour
for a,b,c in itertools.combinations(P,3):
    yab,ybc,yac=same(a,b),same(b,c),same(a,c)
    for u,v,w in ((yab,ybc,yac),(yab,yac,ybc),(yac,ybc,yab)):
        if u is None or v is None: continue
        cl.append([-u,-v] if w is None else [-u,-v,w])
# colour count via first occurrence
F=[]
for idx,p in enumerate(P):
    f=pool.id(('f',p)); F.append(f)
    prev=[same(q,p) for q in P[:idx] if same(q,p) is not None]
    cl.append([f]+prev); cl += [[-f,-x] for x in prev]
cl += CardEnc.atmost(F,n,vpool=pool,encoding=EncType.totalizer).clauses
# normal form: most frequent colour on diagonal
for i,k in itertools.combinations(range(min(diag,r,s)),2): cl.append([Q(i,k,i,k)])
for j in range(s): cl.append([-S(0,j)])
for i in range(r): cl.append([-S(i,0)])
if 'minocc' in opts:   # every colour occurs in >=2 columns (from 10*15=28 when (r,s,n)=(10,16,28))
    for p in P: cl.append([same(p,q) for q in P if same(p,q) is not None])
if 'nik' in opts:
    k0=int(opts['nik'])
    for (i,k) in RP:
        cl += CardEnc.atleast([Q(i,k,j,l) for (j,l) in CP],k0,vpool=pool,encoding=EncType.seqcounter).clauses
if 'nowit' not in opts:
    T=[pool.id(('T',i)) for i in range(r)]; U=[pool.id(('U',j)) for j in range(s)]
    Zv={}
    for (i,k) in RP:
        for (j,l) in CP:
            z=pool.id(('z',i,k,j,l)); Zv[i,k,j,l]=z; cl.append([-z,Q(i,k,j,l)])
    for i in range(r):
        xors.append(([Zv[a,b,j,l] for (a,b) in RP if i in (a,b) for (j,l) in CP]+[T[i]],False))
    for j in range(s):
        xors.append(([Zv[i,k,a,b] for (i,k) in RP for (a,b) in CP if j in (a,b)]+[U[j]],False))
    cl += CardEnc.atmost(T,2,vpool=pool,encoding=EncType.seqcounter).clauses
    cl += CardEnc.atmost(U,2,vpool=pool,encoding=EncType.seqcounter).clauses
    # parity of |T| and |U| even automatically (each z contributes 2 to each); require nonzero target
    cl.append(T+U)
    case=opts.get('case')
    if case=='22': cl += [T[:]] + [U[:]]
    if case=='20': cl += [T[:]] + [[-u] for u in U]
    if case=='02': cl += [[-t] for t in T] + [U[:]]
    for (i,k) in RP:
        for (j,l) in CP:
            cl.append([-T[i],-T[k],-U[j],-U[l],-Q(i,k,j,l)])
print('ng_sat',(r,s,n),opts,'diag',diag,'vars',pool.top,'clauses',len(cl),'xors',len(xors),flush=True)
import pycryptosat
sol=pycryptosat.Solver(threads=1,time_limit=tl)
sol.add_clauses(cl)
for vs,rhs in xors: sol.add_xor_clause(vs,rhs)
t0=time.time(); res,model=sol.solve()
print('result',res,'time %.1f'%(time.time()-t0),flush=True)
if res:
    lab={}; M=[[0]*s for _ in range(r)]
    for idx,p in enumerate(P):
        cls=None
        for q in P[:idx]:
            y=same(q,p)
            if y is not None and model[y]: cls=lab[q]; break
        if cls is None: cls=len(set(lab.values()))+1
        lab[p]=cls
    M=[[(-1 if model[S(i,j)] else 1)*lab[(i,j)] for j in range(s)] for i in range(r)]
    for row in M: print(' '.join('%3d'%v for v in row))
    if 'nowit' not in opts: print('target rows',[i for i in range(r) if model[T[i]]],'cols',[j for j in range(s) if model[U[j]]])
    sys.path.insert(0,'a4bin')
    from verify import verify
    from icore import is_intercalate, is_graded
    C=[[abs(v) for v in row] for row in M]
    print('verify(sum of squares identity)',verify(M,n)[:2],'intercalate',is_intercalate(C),'graded',is_graded(C),flush=True)
    open('found_%d_%d_%d_%s.txt'%(r,s,n,int(time.time())),'w').write('\n'.join(' '.join(map(str,row)) for row in M)+'\n')
