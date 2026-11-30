# structure of the 2-dim kernel for nu_2(P^6), k=13 (mod p)
import sys, random, numpy as np
sys.path.insert(0,'.')
from vk import setup, P
from flint import nmod_mat, nmod_poly
n,d,k=6,2,int(sys.argv[2]) if len(sys.argv)>2 else 13
seed=int(sys.argv[1])
M,M2,pairs=setup(n,d); N=len(M)
rnd=random.Random(seed)
U=[[rnd.randrange(1,P) for _ in range(n+1)] for _ in range(k)]
E=[[ (lambda u,m: __import__('functools').reduce(lambda a,b:a*b%P,[pow(x,e,P) for x,e in zip(u,m)],1))(u,m) for m in M] for u in U]
Nl,w=nmod_mat(E,P).nullspace(); w=N-k
Q=np.array([[int(Nl[i,j]) for j in range(w)] for i in range(N)],dtype=np.int64)
iu=np.triu_indices(w)
rows=[]
for cc in range(len(M2)):
    a,b=pairs[cc]; rows.append(((Q[a].T@Q[b])%P)[iu])
R=nmod_mat([[int(x) for x in r] for r in rows],P)
K,kd=R.nullspace(); print('kernel dim',kd)
Ss=[]
for t in range(kd):
    S=[[0]*w for _ in range(w)]
    for idx,(i,j) in enumerate(zip(*iu)):
        v=int(K[idx,t]); S[i][j]=v; S[j][i]=v   # S symmetric, q_i q_j coefficient (i<=j)
    Ss.append(S)
for S in Ss: print('rank',nmod_mat(S,P).rank())
if kd>=2:
    vals=[]
    for t in range(w+1):
        A=nmod_mat([[ (Ss[0][i][j]+t*Ss[1][i][j])%P for j in range(w)] for i in range(w)],P)
        vals.append(int(A.det()))
    xs=list(range(w+1)); poly=nmod_poly([0],P)
    for i,xi in enumerate(xs):
        L=nmod_poly([1],P); den=1
        for j,xj in enumerate(xs):
            if j!=i: L*=nmod_poly([-xj%P,1],P); den=den*(xi-xj)%P
        poly+=L*(vals[i]*pow(den,P-2,P)%P)
    c,fac=poly.factor()
    print('det pencil degree',poly.degree(),'factors',[(f.degree(),e) for f,e in fac])
    for f,e in fac:
        if f.degree()==1:
            co=[int(x) for x in f.coeffs()]; r=(-co[0]*pow(co[1],P-2,P))%P
            A=nmod_mat([[ (Ss[0][i][j]+r*Ss[1][i][j])%P for j in range(w)] for i in range(w)],P)
            print(' root rank',A.rank(),'mult',e)
