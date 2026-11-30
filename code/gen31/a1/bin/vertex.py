# vertices of singular members of the extra pencil (nu_2 P^6, k=13): are they on Y = phi(P^6)?
import sys, random, itertools, functools
import numpy as np
from flint import nmod_mat, nmod_poly
import sympy as sp
p=32003; n=6; k=13; seed=int(sys.argv[1])
M=[]
for c in itertools.combinations_with_replacement(range(n+1),2):
    e=[0]*(n+1)
    for i in c: e[i]+=1
    M.append(tuple(e))
M4=[]
for c in itertools.combinations_with_replacement(range(n+1),4):
    e=[0]*(n+1)
    for i in c: e[i]+=1
    M4.append(tuple(e))
ix4={m:i for i,m in enumerate(M4)}
N=len(M); rnd=random.Random(seed)
U=[[rnd.randrange(1,p) for _ in range(n+1)] for _ in range(k)]
ev=lambda u,m: functools.reduce(lambda a,b:a*b%p,[pow(x,e,p) for x,e in zip(u,m)],1)
Nl,w=nmod_mat([[ev(u,m) for m in M] for u in U],p).nullspace(); w=N-k
Q=[[int(Nl[i,j]) for i in range(N)] for j in range(w)]   # quadrics q_j as coefficient lists
pairs=[(i,j) for i in range(w) for j in range(i,w)]
rows=[[0]*len(pairs) for _ in M4]
for c,(i,j) in enumerate(pairs):
    for a,ma in enumerate(M):
        if Q[i][a]==0: continue
        for b,mb in enumerate(M):
            if Q[j][b]==0: continue
            r=ix4[tuple(x+y for x,y in zip(ma,mb))]; rows[r][c]=(rows[r][c]+Q[i][a]*Q[j][b])%p
K,kd=nmod_mat(rows,p).nullspace(); print('kernel',kd)
S=[]
for t in range(kd):
    A=[[0]*w for _ in range(w)]
    for c,(i,j) in enumerate(pairs):
        v=int(K[c,t])
        if i==j: A[i][i]=2*v%p
        else: A[i][j]=v; A[j][i]=v
    S.append(A)
# find a rational root of det(S0 + r S1)
vals=[int(nmod_mat([[ (S[0][i][j]+t*S[1][i][j])%p for j in range(w)] for i in range(w)],p).det()) for t in range(w+1)]
poly=nmod_poly([0],p)
for i in range(w+1):
    L=nmod_poly([1],p); den=1
    for j in range(w+1):
        if j!=i: L*=nmod_poly([-j%p,1],p); den=den*(i-j)%p
    poly+=L*(vals[i]*pow(den,p-2,p)%p)
c,fac=poly.factor(); print('det factors',[(f.degree(),e) for f,e in fac])
ys=sp.symbols('x0:7')
qpolys=[sum(cf*sp.prod([ys[i]**e for i,e in enumerate(m)]) for cf,m in zip(q,M)) for q in Q]
for f,e in fac:
    if f.degree()!=1: continue
    co=[int(x) for x in f.coeffs()]; r=(-co[0]*pow(co[1],p-2,p))%p
    A=nmod_mat([[ (S[0][i][j]+r*S[1][i][j])%p for j in range(w)] for i in range(w)],p)
    V,vd=A.nullspace(); y=[int(V[i,0]) for i in range(w)]; print(' singular member rank',w-vd)
    # hyperplane {c : sum c_i y_i = 0} in W ; basis
    H,hd=nmod_mat([y],p).nullspace()
    hq=[sp.expand(sum(int(H[i,j])*qpolys[i] for i in range(w))) for j in range(hd)]
    aff=[sp.expand(h.subs(ys[0],1)) for h in hq]
    G=sp.groebner(aff,*ys[1:],modulus=p,order='grevlex')
    lms=[sp.Poly(g,*ys[1:]).monoms(order='grevlex')[0] for g in G.exprs]
    std=0
    for deg in range(0,8):
        for m in itertools.product(range(deg+1),repeat=6):
            if sum(m)==deg and not any(all(m[i]>=l[i] for i in range(6)) for l in lms): std+=1
    print('  base locus of the 14 quadrics (affine x0=1): #points =',std,'(13 = only Z; 14 => vertex on Y)')
