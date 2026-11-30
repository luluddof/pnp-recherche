# hypercube C4 helpers
import itertools
def edges(n):
    E=[]
    for v in range(1<<n):
        for i in range(n):
            if not v>>i&1: E.append((v,v|1<<i))
    return E
def eindex(n):
    E=edges(n); return E,{e:k for k,e in enumerate(E)}
def squares(n):
    E,idx=eindex(n); S=[]
    for v in range(1<<n):
        for i in range(n):
            for j in range(i+1,n):
                if v>>i&1 or v>>j&1: continue
                a=v; b=v|1<<i; c=v|1<<j; d=v|1<<i|1<<j
                S.append((idx[(a,b)],idx[(a,c)],idx[(b,d)],idx[(c,d)]))
    return E,idx,S
def check(n,edgelist):
    """independent checker: edgelist of vertex pairs; returns (num edges, num C4)"""
    es=set()
    for u,v in edgelist:
        x=u^v; assert x and x&(x-1)==0 and 0<=u<(1<<n) and 0<=v<(1<<n)
        es.add((min(u,v),max(u,v)))
    adj={}
    for u,v in es: adj.setdefault(u,set()).add(v); adj.setdefault(v,set()).add(u)
    # any C4 in a subgraph of Q_n is a square; count pairs at distance 2 with 2 common nbrs
    c4=0
    for u in adj:
        for w in range(1<<n):
            if w<=u: continue
            if bin(u^w).count('1')!=2: continue
            if w in adj and len(adj[u]&adj[w])>=2: c4+=1
    return len(es),c4

def autos(n):
    """list of edge permutations (as lists) for all automorphisms of Q_n"""
    import numpy as np
    E,idx=eindex(n)
    P=[]
    for perm in itertools.permutations(range(n)):
        for t in range(1<<n):
            def phi(v):
                w=0
                for i in range(n):
                    if v>>i&1: w|=1<<perm[i]
                return w^t
            p=[]
            for (u,w) in E:
                a,b=phi(u),phi(w)
                p.append(idx[(min(a,b),max(a,b))])
            P.append(p)
    return np.array(P,dtype=np.int32)

def canon(P,x):
    """x: 0/1 numpy vector over edges; returns canonical bytes (lexmax image) and count of stabilizer"""
    import numpy as np
    # image y = x∘p^{-1}: y[p[e]]=x[e]; equivalently orbit as set of index sets
    imgs=np.zeros((P.shape[0],P.shape[1]),dtype=np.uint8)
    rows=np.arange(P.shape[0])[:,None]
    imgs[rows,P]=x[None,:]
    packed=np.packbits(imgs,axis=1)
    # lexicographic max row
    v=packed.view(np.dtype((np.void,packed.shape[1])))[:,0]
    order=np.argsort(v)
    best=packed[order[-1]]
    stab=int(np.sum(np.all(packed==best,axis=1)))
    return best.tobytes(),stab,imgs

def vautos(n):
    import numpy as np
    V=[]
    for perm in itertools.permutations(range(n)):
        base=[0]*(1<<n)
        for v in range(1<<n):
            w=0
            for i in range(n):
                if v>>i&1: w|=1<<perm[i]
            base[v]=w
        for t in range(1<<n):
            V.append([b^t for b in base])
    return np.array(V,dtype=np.int32)

def vperm_to_eperm(n,Vp):
    import numpy as np
    E,idx=eindex(n)
    Ea=np.array(E)
    out=np.zeros((Vp.shape[0],len(E)),dtype=np.int32)
    lut=-np.ones((1<<n,1<<n),dtype=np.int32)
    for k,(u,w) in enumerate(E): lut[u,w]=k; lut[w,u]=k
    for r in range(Vp.shape[0]):
        out[r]=lut[Vp[r][Ea[:,0]],Vp[r][Ea[:,1]]]
    return out
