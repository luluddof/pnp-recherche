# for nu_2(P^6), k=12 general points u_t and a general x: span of quadrics y -> B_Q(nu2 x, nu2 y), Q in kernel_12;
# expect dim 8 (defect); compute base locus in P^6 of this linear system (Groebner mod p).
import sys, random, itertools
from flint import nmod_mat
import sympy as sp
p=32003
n=6; seed=int(sys.argv[1]); k=12
M=[e for e in itertools.product(range(3),repeat=n+1) if sum(e)==2]; N=len(M)
groups={}
for i in range(N):
    for j in range(i,N):
        t=tuple(a+b for a,b in zip(M[i],M[j])); groups.setdefault(t,[]).append((i,j))
quads=[(prs[0],pr) for t,prs in sorted(groups.items()) for pr in prs[1:]]; D=len(quads)
def nu(u): 
    r=[]
    for m in M:
        v=1
        for x,e in zip(u,m): v=v*pow(x,e,p)%p
        r.append(v)
    return r
def Ap(q,pt):  # A*pt for quadric x_a x_b - x_c x_d, A symmetric with Q(X)=X^T A X -> 2A pt = gradient
    v=[0]*N
    for (a,b),s in ((q[0],1),(q[1],-1)):
        if a==b: v[a]=(v[a]+2*s*pt[a])%p
        else: v[a]=(v[a]+s*pt[b])%p; v[b]=(v[b]+s*pt[a])%p
    return v
rnd=random.Random(seed)
U=[[rnd.randrange(1,p) for _ in range(n+1)] for _ in range(k)]
P_=[nu(u) for u in U]
A=nmod_mat([[Ap(q,pt)[r] for q in quads] for pt in P_ for r in range(N)],p)
K,kd=A.nullspace(); print('kernel_12 dim',kd)
x=[rnd.randrange(1,p) for _ in range(n+1)]; px=nu(x)
grads=[]
for c in range(kd):
    g=[0]*N
    for qi,q in enumerate(quads):
        cq=int(K[qi,c])
        if cq:
            v=Ap(q,px); g=[(a+cq*b)%p for a,b in zip(g,v)]
    grads.append(g)
G=nmod_mat(grads,p); print('rank of gradient system at x (loss at step 13):',G.rank())
ys=sp.symbols('y0:7')
polys=[]
for g in grads:
    polys.append(sum(int(c)*sp.prod([ys[i]**e for i,e in enumerate(m)]) for c,m in zip(g,M)))
# check vanishing at u_t and x
chk=[all(sp.Poly(f,*ys,modulus=p).eval(dict(zip(ys,u)))%p==0 for f in polys) for u in U+[x]]
print('vanish at u_t and x:',all(chk))
# dehomogenize y0=1
aff=[sp.expand(f.subs(ys[0],0).subs(ys[1],1)) for f in polys]
V=ys[2:]
Gb=sp.groebner(aff,*V,modulus=p,order='grevlex')
print('groebner done, #gens',len(Gb.exprs))
# count solutions: dimension of quotient via leading monomials (zero-dim check)
lms=[sp.Poly(g,*V).monoms(order='grevlex')[0] for g in Gb.exprs]
# enumerate standard monomials up to degree 10
std=0; zero=True
for deg in range(0,12):
    cnt=0
    for m in itertools.product(range(deg+1),repeat=5):
        if sum(m)!=deg: continue
        if not any(all(m[i]>=l[i] for i in range(5)) for l in lms): cnt+=1
    std+=cnt
    if deg==11 and cnt>0: zero=False
print('P^5=P(V/x), chart z1=1: standard monomials (affine chart y0=1, deg<=11):',std,'zero-dim' if zero else 'NOT zero-dim (positive-dim base locus?)')

print(Gb.exprs[:3] if std<20 else '')
