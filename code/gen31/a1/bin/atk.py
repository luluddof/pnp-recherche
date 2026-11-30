# kernel_k at a single k (default: counting bound s_min) for nu_d(P^n), mod p. kernel 0 => qp <= k (rigorous over Q).
import sys, random, numpy as np, time
from math import comb
from vk import setup, P
from flint import nmod_mat
def smin(n,d):
    N=comb(n+d,d); c=N-1-n; D=comb(N+1,2)-comb(n+2*d,n); k=0; s=0
    while s<D: s+=c-k; k+=1
    return k
def kernel_at(n,d,k,seed):
    M,M2,pairs=setup(n,d); N=len(M); rnd=random.Random(seed)
    U=[[rnd.randrange(1,P) for _ in range(n+1)] for _ in range(k)]
    def ev(u,m):
        v=1
        for x,e in zip(u,m): v=v*pow(x,e,P)%P
        return v
    E=nmod_mat([[ev(u,m) for m in M] for u in U],P)
    Nl,w=E.nullspace(); assert w==N-k
    Q=np.array([[int(Nl[i,j]) for j in range(w)] for i in range(N)],dtype=np.int64)
    iu=np.triu_indices(w)
    R=nmod_mat([[int(x) for x in ((Q[pairs[c][0]].T@Q[pairs[c][1]])%P)[iu]] for c in range(len(M2))],P)
    return comb(w+1,2)-R.rank()
for a in sys.argv[2:]:
    n,d=map(int,a.split(',')); k=smin(n,d); t=time.time()
    print(f"(n,d)=({n},{d}) s_min={k} kernel(s_min)={kernel_at(n,d,k,int(sys.argv[1]))}  [{time.time()-t:.0f}s]",flush=True)
