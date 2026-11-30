# maximal-rank scan: rank of mu: S^2 (I_Z)_d -> (I_Z^(2))_{2d} for k random points, all k=1..N-1, mod p
import sys, random, numpy as np
from math import comb
from vk import setup, P
from flint import nmod_mat
def run(n,d,seed):
    M,M2,pairs=setup(n,d); N=len(M); rnd=random.Random(seed)
    U=[[rnd.randrange(1,P) for _ in range(n+1)] for _ in range(N)]
    def ev(u,m):
        v=1
        for x,e in zip(u,m): v=v*pow(x,e,P)%P
        return v
    E=[[ev(u,m) for m in M] for u in U]
    # conditions for double points in degree 2d: f(u)=0 and partials (n+1 of them; Euler => f(u)=0 implied)
    dconds=[]
    for u in U:
        rows=[]
        for i in range(n+1):
            r=[]
            for m in M2:
                if m[i]==0: r.append(0)
                else:
                    mm=list(m); mm[i]-=1; r.append(m[i]*ev(u,mm)%P)
            rows.append(r)
        dconds.append(rows)
    out=[]
    for k in range(1,N):
        Nl,w=nmod_mat(E[:k],P).nullspace(); assert w==N-k
        Q=np.array([[int(Nl[i,j]) for j in range(w)] for i in range(N)],dtype=np.int64)
        iu=np.triu_indices(w)
        R=nmod_mat([[int(x) for x in ((Q[pairs[c][0]].T@Q[pairs[c][1]])%P)[iu]] for c in range(len(M2))],P)
        r=R.rank()
        sym=len(M2)-nmod_mat(sum(dconds[:k],[]),P).rank()
        exp=min(comb(w+1,2),sym)
        out.append((k,r,comb(w+1,2),sym))
        if r!=exp: print(f"  (n,d)=({n},{d}) k={k}: rank={r}, C(w+1,2)={comb(w+1,2)}, dim I^(2)={sym} (AH-expected {max(0,len(M2)-k*(n+1))}) -> NOT max rank, defect {exp-r}",flush=True)
    print(f"(n,d)=({n},{d}) scanned k=1..{N-1}",flush=True)
if __name__=='__main__':
    seed=int(sys.argv[1])
    for a in sys.argv[2:]:
        n,d=map(int,a.split(',')); run(n,d,seed)
