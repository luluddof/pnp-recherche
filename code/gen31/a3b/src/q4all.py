# enumerate ALL labelled C4-free subgraphs of Q4 with >= kmin edges (brute force DFS), then orbits
import sys,numpy as np,numba,pickle,time
from qc import *
kmin=int(sys.argv[1])
E,idx,S=squares(4); N=len(E)
sqmask=np.zeros(N,dtype=np.int64)  # not used
# squares as bitmasks over edges
SQ=np.array([(1<<a)|(1<<b)|(1<<c)|(1<<d) for a,b,c,d in S],dtype=np.int64)
# for each edge, the squares that contain it
inc=[[s for s in range(len(S)) if e in S[s]] for e in range(N)]
maxinc=max(len(x) for x in inc)
INC=-np.ones((N,maxinc),dtype=np.int64)
for e in range(N):
    for t,s in enumerate(inc[e]): INC[e,t]=s
@numba.njit(cache=True)
def run(SQ,INC,N,kmin,out):
    # iterative DFS: decide edges 0..N-1 include/exclude; prune: included + remaining < kmin
    cnt=0
    dec=np.zeros(N+1,dtype=np.int64)  # 0: next try include, 1: next try exclude, 2: done
    cur=np.int64(0); i=0; ninc=0
    dec[0]=0
    while i>=0:
        if i==N:
            if out.shape[0]>cnt: out[cnt]=cur
            cnt+=1
            i-=1; continue
        if dec[i]==0:
            dec[i]=1
            # try include edge i
            ok=True
            nc=cur|(np.int64(1)<<i)
            for t in range(INC.shape[1]):
                s=INC[i,t]
                if s>=0 and (nc&SQ[s])==SQ[s]: ok=False
            if ok:
                # set and descend
                cur=nc; ninc+=1; i+=1; dec[i]=0; continue
        if dec[i]==1:
            dec[i]=2
            # undo include if it was included
            if (cur>>i)&1:
                cur&=~(np.int64(1)<<i); ninc-=1
            # try exclude: prune
            if ninc+(N-i-1)>=kmin:
                i+=1; dec[i]=0; continue
        # dec==2: backtrack
        if (cur>>i)&1:
            cur&=~(np.int64(1)<<i); ninc-=1
        i-=1
    return cnt
t=time.time()
c=run(SQ,INC,N,kmin,np.zeros(0,dtype=np.int64)); print('count',c,time.time()-t,flush=True)
out=np.zeros(c,dtype=np.int64); run(SQ,INC,N,kmin,out)
X=((out[:,None]>>np.arange(N)[None,:])&1).astype(np.uint8)
assert (X.sum(1)>=kmin).all()
np.save(f'../q4lab_ge{kmin}.npy',X)
import collections; print(collections.Counter(X.sum(1).tolist()))
