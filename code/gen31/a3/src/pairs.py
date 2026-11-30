# Q_n = Q_m x K2 (m=n-1). Graph on Q_m as adjacency masks: for each even vertex (index in evens) mask over odd vertices.
import numpy as np, numba
from qc import *
def setup(m):
    E,idx=eindex(m)
    ev=[v for v in range(1<<m) if bin(v).count('1')%2==0]; od=[v for v in range(1<<m) if bin(v).count('1')%2==1]
    ei={v:k for k,v in enumerate(ev)}; oi={v:k for k,v in enumerate(od)}
    # for each edge: (even index, odd index)
    eo=np.array([(ei[u],oi[w]) if u in ei else (ei[w],oi[u]) for (u,w) in E],dtype=np.int64)
    return E,idx,ev,od,eo
def to_masks(X,eo,h):
    """X: (k,N) 0/1 -> (k,h) uint64 masks"""
    out=np.zeros((X.shape[0],h),dtype=np.uint64)
    for e,(a,b) in enumerate(eo):
        out[:,a]|=(X[:,e].astype(np.uint64)<<np.uint64(b))
    return out
@numba.njit(cache=True)
def matching(adj,h):
    # Kuhn: left = evens (h), right = odds (h); adj[i] uint64 mask
    matchR=-np.ones(h,dtype=np.int64)
    res=0
    for s in range(h):
        # DFS via explicit stack with visited mask
        visited=np.uint64(0)
        # iterative augmenting path search (BFS with parents)
        parentL=-np.ones(h,dtype=np.int64)  # for right vertex r: left vertex from which reached
        queue=np.empty(h,dtype=np.int64); qh=0; qt=0
        queue[qt]=s; qt+=1
        found=-1
        while qh<qt and found<0:
            u=queue[qh]; qh+=1
            cand=adj[u]&~visited
            while cand!=0 and found<0:
                r=0
                c=cand
                while (c&np.uint64(1))==0:
                    c>>=np.uint64(1); r+=1
                cand&=~(np.uint64(1)<<np.uint64(r))
                visited|=np.uint64(1)<<np.uint64(r)
                parentL[r]=u
                if matchR[r]<0: found=r
                else:
                    queue[qt]=matchR[r]; qt+=1
        if found>=0:
            res+=1
            r=found
            while True:
                u=parentL[r]
                # find which right vertex u was matched to (if any), set
                prev=-1
                for rr in range(h):
                    if matchR[rr]==u: prev=rr
                matchR[r]=u
                if prev<0 or u==s: break
                r=prev
    return res
@numba.njit(cache=True)
def nu_all(Amask,Bmasks,h):
    k=Bmasks.shape[0]; out=np.empty(k,dtype=np.int64)
    adj=np.empty(h,dtype=np.uint64)
    for j in range(k):
        for i in range(h): adj[i]=Amask[i]&Bmasks[j,i]
        out[j]=matching(adj,h)
    return out

@numba.njit(cache=True)
def _aug(u,adj,matchR,visited):
    # iterative DFS augmenting path from left u; returns True if augmented
    h=adj.shape[0]
    stackU=np.empty(h+1,dtype=np.int64); stackC=np.empty(h+1,dtype=np.uint64); viaR=np.empty(h+1,dtype=np.int64)
    sp=0; stackU[0]=u; stackC[0]=adj[u]&~visited[0]; 
    while sp>=0:
        c=stackC[sp]&~visited[0]
        if c==0:
            sp-=1; continue
        # lowest set bit
        lb=c&(~c+np.uint64(1))
        r=0; t=lb
        while t>np.uint64(1):
            t>>=np.uint64(1); r+=1
        visited[0]|=lb
        stackC[sp]=c&~lb
        viaR[sp]=r
        if matchR[r]<0:
            # augment along stack
            for k in range(sp,-1,-1):
                matchR[viaR[k]]=stackU[k]
            return True
        sp+=1; stackU[sp]=matchR[r]; stackC[sp]=adj[matchR[r]]&~visited[0]
    return False
@numba.njit(cache=True)
def nu_all2(Amask,Bmasks,h,limit):
    """returns nu, but stops early once nu>limit (returns limit+1)"""
    k=Bmasks.shape[0]; out=np.empty(k,dtype=np.int64)
    adj=np.empty(h,dtype=np.uint64); matchR=np.empty(h,dtype=np.int64); vis=np.zeros(1,dtype=np.uint64)
    for j in range(k):
        for i in range(h): adj[i]=Amask[i]&Bmasks[j,i]; matchR[i]=-1
        res=0
        # greedy first
        for u in range(h):
            vis[0]=np.uint64(0)
            if _aug(u,adj,matchR,vis):
                res+=1
                if res>limit: break
        out[j]=res
    return out

@numba.njit(cache=True,inline='always')
def _ctz(x):
    r=0
    while (x&np.uint64(1))==0:
        x>>=np.uint64(1); r+=1
    return r
@numba.njit(cache=True)
def nu_all3(Amask,Bmasks,h,limit):
    k=Bmasks.shape[0]; out=np.empty(k,dtype=np.int64)
    adj=np.empty(h,dtype=np.uint64); matchR=np.empty(h,dtype=np.int64)
    stackU=np.empty(h+1,dtype=np.int64); stackC=np.empty(h+1,dtype=np.uint64); viaR=np.empty(h+1,dtype=np.int64)
    for j in range(k):
        freeR=np.uint64(0)
        for i in range(h):
            adj[i]=Amask[i]&Bmasks[j,i]; matchR[i]=-1
        res=0
        # greedy initial matching
        matchedL=np.uint64(0); usedR=np.uint64(0)
        for u in range(h):
            c=adj[u]&~usedR
            if c!=0:
                lb=c&(~c+np.uint64(1)); r=_ctz(lb); usedR|=lb; matchR[r]=u; matchedL|=np.uint64(1)<<np.uint64(u); res+=1
        if res<=limit:
          for u in range(h):
            if (matchedL>>np.uint64(u))&np.uint64(1): continue
            visited=np.uint64(0)
            sp=0; stackU[0]=u; stackC[0]=adj[u]
            aug=False
            while sp>=0:
                c=stackC[sp]&~visited
                if c==0:
                    sp-=1; continue
                lb=c&(~c+np.uint64(1)); r=_ctz(lb)
                visited|=lb; stackC[sp]=c&~lb; viaR[sp]=r
                if matchR[r]<0:
                    for kk in range(sp,-1,-1):
                        matchR[viaR[kk]]=stackU[kk]
                    aug=True; break
                sp+=1; stackU[sp]=matchR[r]; stackC[sp]=adj[matchR[r]]
            if aug:
                res+=1
                if res>limit: break
        out[j]=min(res,limit+1)
    return out
