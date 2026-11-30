# Graded ansatz, symbolic: rows a_0..a_{r-1}, cols b_0..b_{s-1} in Z_2^m (bit variables), colour(i,j)=a_i+b_j.
# Covers ALL graded formulas with span dim <= m (m=r-1 covers everything since a_0=0).
# Signs via conditional XOR (cms).  Normal form: a_0=b_0=0, b_i=a_i for i<diag (most frequent colour = 0), a_1=e_1.
# usage: gg_sym.py r s n m timelimit [diag=t]
import sys, itertools, time, math
sys.path.insert(0,'.')
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from verify import verify
from core import sign_matrix
r,s,n,m=map(int,sys.argv[1:5]); tl=float(sys.argv[5])
opts=dict(o.split('=') for o in sys.argv[6:])
diag=int(opts.get('diag',math.ceil(r*s/n)))
pool=IDPool(); cl=[]; xors=[]
A=lambda i,t: pool.id(('a',i,t)); B=lambda j,t: pool.id(('b',j,t)); S=lambda i,j: pool.id(('s',i,j))
def xor_def(v,ins):  # v <-> xor(ins), via cms xor: xor(ins+[v]) = 0
    xors.append((ins+[v],False))
D={}; E={}
for i,k in itertools.combinations(range(r),2):
    D[i,k]=[pool.id(('D',i,k,t)) for t in range(m)]
    for t in range(m): xor_def(D[i,k][t],[A(i,t),A(k,t)])
    cl.append(D[i,k][:])   # a_i != a_k
for j,l in itertools.combinations(range(s),2):
    E[j,l]=[pool.id(('E',j,l,t)) for t in range(m)]
    for t in range(m): xor_def(E[j,l][t],[B(j,t),B(l,t)])
    cl.append(E[j,l][:])
Y={}
for (i,k) in D:
    for (j,l) in E:
        y=pool.id(('y',i,k,j,l)); Y[i,k,j,l]=y
        ne=[]
        for t in range(m):
            q=pool.id(('q',i,k,j,l,t)); xor_def(q,[D[i,k][t],E[j,l][t]]); ne.append(q)
        # y <-> all q false
        cl.append([y]+ne); cl += [[-y,-q] for q in ne]
        vs=[S(i,j),S(k,l),S(i,l),S(k,j)]
        d=pool.id(('d',i,k,j,l)); cl.append([-y,-d]); xors.append((vs+[d],True))
# first occurrence counting: position p=(i,j) in row-major order is 'new' iff no earlier position has same colour
F=[]
for i in range(r):
    for j in range(s):
        f=pool.id(('f',i,j)); F.append(f)
        prev=[]
        for k in range(i):
            for l in range(s):
                if l==j: continue
                prev.append(Y[k,i,min(j,l),max(j,l)] if True else None)
        # careful: Y indexed (k,i,j',l') with j'<l' meaning a_k+a_i = b_j'+b_l' ; same colour of (k,l),(i,j) iff a_k+a_i=b_l+b_j
        cl.append([f]+prev); cl += [[-f,-p] for p in prev]
cl += CardEnc.atmost(F,n,vpool=pool,encoding=EncType.totalizer).clauses
# normal form
for t in range(m): cl.append([-A(0,t)]); cl.append([-B(0,t)])
for i in range(1,min(diag,r,s)):
    for t in range(m): cl += [[-A(i,t),B(i,t)],[A(i,t),-B(i,t)]]
if r>1:
    for t in range(m): cl.append([A(1,t)] if t==0 else [-A(1,t)])
for j in range(s): cl.append([-S(0,j)])
for i in range(r): cl.append([-S(i,0)])
print('graded-sym',(r,s,n),'m',m,'diag',diag,'vars',pool.top,'clauses',len(cl),'xors',len(xors),flush=True)
import pycryptosat
sol=pycryptosat.Solver(threads=1,time_limit=tl)
sol.add_clauses(cl)
for vs,rhs in xors: sol.add_xor_clause(vs,rhs)
t0=time.time(); res,model=sol.solve()
print('result',res,'time %.1f'%(time.time()-t0),flush=True)
if res:
    av=[sum(model[A(i,t)]<<t for t in range(m)) for i in range(r)]
    bv=[sum(model[B(j,t)]<<t for t in range(m)) for j in range(s)]
    print('A',av,'B',bv,'|A+B|',len(set(a^b for a in av for b in bv)))
    M=sign_matrix([[a^b for b in bv] for a in av]); print('linsign',M is not None)
    if M: print('verify',verify(M)[:2])
