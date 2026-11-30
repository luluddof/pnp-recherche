# kernel_k = dim ker( S^2 (I_Z)_d -> S_{2d} ) for k random integer points of P^n, computed mod p.
# Equals dim of quadrics in I_2(nu_d P^n) singular at the k points nu_d(u_t)  (= I_2 of the projection).
# kernel_Q(point) <= kernel_p(point) (rank_p <= rank_Q); generic kernel <= kernel at any point.
import sys, itertools, random
import numpy as np
from math import comb
from flint import nmod_mat
P=33554393   # prime < 2^25
def mons(n,d):
    out=[]
    for c in itertools.combinations_with_replacement(range(n+1),d):
        e=[0]*(n+1)
        for i in c: e[i]+=1
        out.append(tuple(e))
    return out
def setup(n,d):
    M=mons(n,d); M2=mons(n,2*d); ix2={m:i for i,m in enumerate(M2)}
    pairs={}
    for a,ma in enumerate(M):
        for b,mb in enumerate(M):
            c=ix2[tuple(x+y for x,y in zip(ma,mb))]; pairs.setdefault(c,([],[]))
            pairs[c][0].append(a); pairs[c][1].append(b)
    return M,M2,pairs
def kernel_seq(n,d,seed=1,kmax=None,verbose=False):
    M,M2,pairs=setup(n,d); N=len(M); c=N-1-n
    D=comb(N+1,2)-len(M2)
    rnd=random.Random(seed)
    U=[[rnd.randrange(1,P) for _ in range(n+1)] for _ in range(kmax or c)]
    E=[[1]*N for _ in U]
    for t,u in enumerate(U):
        for j,m in enumerate(M):
            v=1
            for ui,ei in zip(u,m): v=v*pow(ui,ei,P)%P
            E[t][j]=v
    out=[]
    for k in range(1,(kmax or c)+1):
        A=nmod_mat(E[:k],P); 
        assert A.rank()==k
        Nl,nul=A.nullspace()   # columns
        w=N-k; assert nul==w
        Q=np.array([[int(Nl[i,j]) for j in range(w)] for i in range(N)],dtype=np.int64)
        iu=np.triu_indices(w)
        rows=[]
        for cc in range(len(M2)):
            a,b=pairs[cc]
            S=(Q[a].T @ Q[b]) % P
            rows.append(S[iu])
        R=nmod_mat([[int(x) for x in r] for r in rows],P)
        ker=comb(w+1,2)-R.rank()
        exp=max(0,D-sum(c-i for i in range(k)))
        out.append((k,ker,exp))
        if verbose: print(n,d,k,'ker',ker,'expected',exp,'' if ker==exp else '<-- DEVIATION',flush=True)
        if ker==0: break
    return out
if __name__=='__main__':
    seed=int(sys.argv[1])
    for arg in sys.argv[2:]:
        n,d=map(int,arg.split(','))
        o=kernel_seq(n,d,seed)
        M=comb(n+d,d); c=M-1-n; D=comb(M+1,2)-comb(n+2*d,n)
        kl=0;s=0
        while s<D: s+=c-kl; kl+=1
        dev=[x for x in o if x[1]!=x[2]]
        print(f"(n,d)=({n},{d}) N={M} codim={c} dimI2={D} qp_upper={o[-1][0]} count_lower={kl} deviations(k,ker,exp)={dev}",flush=True)
