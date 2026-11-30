# Is the 8-dim image H_x = J_x(R_12) (quadrics in y, singular at x) determined by the projection of the 12 points from x?
# Move u_t -> u_t + lam_t x (same projected configuration), compare H_x.
import sys, random, itertools
from flint import nmod_mat
p=2**31-1; n=6
M=[e for e in itertools.product(range(3),repeat=n+1) if sum(e)==2]; N=len(M)
groups={}
for i in range(N):
    for j in range(i,N):
        t=tuple(a+b for a,b in zip(M[i],M[j])); groups.setdefault(t,[]).append((i,j))
quads=[(prs[0],pr) for t,prs in sorted(groups.items()) for pr in prs[1:]]
def nu(u):
    r=[]
    for m in M:
        v=1
        for x,e in zip(u,m): v=v*pow(x,e,p)%p
        r.append(v)
    return r
def Ap(q,pt):
    v=[0]*N
    for (a,b),s in ((q[0],1),(q[1],-1)):
        if a==b: v[a]=(v[a]+2*s*pt[a])%p
        else: v[a]=(v[a]+s*pt[b])%p; v[b]=(v[b]+s*pt[a])%p
    return v
def H(U,x):
    A=nmod_mat([[Ap(q,nu(u))[r] for q in quads] for u in U for r in range(N)],p)
    K,kd=A.nullspace(); px=nu(x); out=[]
    for c in range(kd):
        g=[0]*N
        for qi,q in enumerate(quads):
            cq=int(K[qi,c])
            if cq: g=[(a+cq*b)%p for a,b in zip(g,Ap(q,px))]
        out.append(g)
    return out
rnd=random.Random(int(sys.argv[1]))
U=[[rnd.randrange(p) for _ in range(n+1)] for _ in range(12)]
x=[rnd.randrange(p) for _ in range(n+1)]
H1=H(U,x)
U2=[[ (a+l*b)%p for a,b in zip(u,x)] for u,l in zip(U,[rnd.randrange(p) for _ in U])]
H2=H(U2,x)
r1=nmod_mat(H1,p).rank(); r2=nmod_mat(H2,p).rank(); r12=nmod_mat(H1+H2,p).rank()
print('rank H1',r1,'rank H2',r2,'rank H1+H2',r12, '=> intrinsic to projected config' if r12==r1==r2 else '=> NOT intrinsic')
