# qp of Veronese nu_d(P^n) by random points (rigorous upper bound) vs counting lower bound (sum_{i<k}(c-i) >= dim I2)
import random, itertools, sys
from flint import nmod_mat
P=2**31-1
def mons(n,d):
    return [e for e in itertools.product(range(d+1),repeat=n+1) if sum(e)==d]
def run(n,d,seed=3):
    M=mons(n,d); N=len(M); ix={m:i for i,m in enumerate(M)}
    # quadric basis: for each degree-2d monomial, pairs (a,b) a<=b with a+b = target; differences with first pair
    groups={}
    for i in range(N):
        for j in range(i,N):
            t=tuple(x+y for x,y in zip(M[i],M[j])); groups.setdefault(t,[]).append((i,j))
    quads=[]
    for t,prs in groups.items():
        for pr in prs[1:]: quads.append((prs[0],pr))   # x_a x_b - x_c x_d
    D=len(quads); c=N-1-n
    rnd=random.Random(seed)
    def Qp(q,p):
        v={}
        for (a,b),s in ((q[0],1),(q[1],-1)):
            if a==b: v[a]=(v.get(a,0)+2*s*p[a])%P
            else:
                v[a]=(v.get(a,0)+s*p[b])%P; v[b]=(v.get(b,0)+s*p[a])%P
        return v
    pts=[]; out=[]
    k=0; prev=D
    while True:
        k+=1
        u=[rnd.randrange(1,P) for _ in range(n+1)]
        p=[]
        for m in M:
            val=1
            for ui,ei in zip(u,m): val=val*pow(ui,ei,P)%P
            p.append(val)
        pts.append(p)
        A=nmod_mat(k*N,D,P)
        for ci,q in enumerate(quads):
            for t,pp in enumerate(pts):
                for r,val in Qp(q,pp).items():
                    if val: A[t*N+r,ci]=val
        ker=D-A.rank()
        out.append(prev-ker); prev=ker
        if ker==0: break
    # counting lower bound
    kl=0; s=0
    while s<D: s+=c-kl; kl+=1
    return dict(n=n,d=d,N=N,codim=c,dimI2=D,qp_upper=k,count_lower=kl,losses=out)
for arg in sys.argv[1:]:
    n,d=map(int,arg.split(','))
    r=run(n,d,seed=int(sys.argv[0:1] and 3)); print(r,'CONJ2.13 holds' if r['losses']==[r['codim']-i for i in range(len(r['losses'])-1)]+[r['losses'][-1]] else 'LOSS PATTERN DIFFERS', flush=True)
