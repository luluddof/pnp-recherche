# own bipartite matching (numba): graph on Q_m, left = even-parity vertices (index v>>1), right = odd (index v>>1)
import numpy as np, numba
from r6lib import my_edges
def edge_lr(m):
    E=my_edges(m); out=[]
    for u,v in E:
        if bin(u).count('1')%2==0: out.append((u>>1,v>>1))
        else: out.append((v>>1,u>>1))
    return np.array(out,dtype=np.int64)
def masks(X,lr,h):
    """X (k,N) 0/1 -> (k,h) uint64 masks: masks[j,l] bit r set iff edge (l,r) in X_j"""
    out=np.zeros((X.shape[0],h),dtype=np.uint64)
    for e,(l,r) in enumerate(lr):
        out[:,l]|=(X[:,e].astype(np.uint64)<<np.uint64(r))
    return out
@numba.njit(cache=True)
def maxmatch(adj,h,cap,mL,mR):
    # BFS-based augmenting paths (one path per BFS); stops when size reaches cap. returns size; mL/mR filled
    for i in range(h): mL[i]=-1; mR[i]=-1
    size=0
    par=np.empty(h,dtype=np.int64); q=np.empty(h,dtype=np.int64)
    for s in range(h):
        if size>=cap: break
        if adj[s]==0: continue
        for i in range(h): par[i]=-1
        qh=0; qt=1; q[0]=s; end=-1
        seen=np.uint64(0)
        while qh<qt and end<0:
            l=q[qh]; qh+=1
            c=adj[l]&~seen
            for r in range(h):
                if (c>>np.uint64(r))&np.uint64(1):
                    seen|=np.uint64(1)<<np.uint64(r); par[r]=l
                    if mR[r]<0: end=r; break
                    q[qt]=mR[r]; qt+=1
        if end>=0:
            r=end
            while r>=0:
                l=par[r]; nr=mL[l]; mL[l]=r; mR[r]=l; r=nr if l!=s else -1
            size+=1
    return size
@numba.njit(cache=True)
def check_matching(adj,h,mL,mR):
    cnt=0
    for l in range(h):
        r=mL[l]
        if r>=0:
            if mR[r]!=l: return -1
            if not ((adj[l]>>np.uint64(r))&np.uint64(1)): return -1
            cnt+=1
    return cnt
@numba.njit(cache=True)
def nu_many(Am,Bm,h,cap,verify):
    k=Bm.shape[0]; out=np.empty(k,dtype=np.int64)
    adj=np.empty(h,dtype=np.uint64); mL=np.empty(h,dtype=np.int64); mR=np.empty(h,dtype=np.int64)
    for j in range(k):
        for i in range(h): adj[i]=Am[i]&Bm[j,i]
        s=maxmatch(adj,h,cap,mL,mR)
        if verify:
            if check_matching(adj,h,mL,mR)!=s: out[j]=-99; continue
        out[j]=s
    return out
