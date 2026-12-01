# G31-R6 independent helpers (no A3/A3b code imported).
# My edge indexing for Q_n: edge (v, v^(1<<i)) with bit i of v = 0 gets index i*2^(n-1) + rank of v among vertices with bit i=0
# (rank = v with bit i deleted).
import itertools, numpy as np, pickle
def drop(v,i): return (v & ((1<<i)-1)) | ((v>>(i+1))<<i)
def ins(w,i,b): return (w & ((1<<i)-1)) | (b<<i) | ((w>>i)<<(i+1))
def my_edges(n):
    h=1<<(n-1); E=[]
    for i in range(n):
        for w in range(h):
            v=ins(w,i,0); E.append((v, v|(1<<i)))
    return E
def my_eid(n,u,v):
    x=u^v; i=x.bit_length()-1; assert x==1<<i
    return i*(1<<(n-1)) + drop(min(u,v),i)
def my_squares(n):
    S=[]
    for v in range(1<<n):
        for i in range(n):
            for j in range(i+1,n):
                if (v>>i)&1 or (v>>j)&1: continue
                a,b,c,d=v,v|1<<i,v|1<<j,v|1<<i|1<<j
                S.append((my_eid(n,a,b),my_eid(n,a,c),my_eid(n,b,d),my_eid(n,c,d)))
    return np.array(S,dtype=np.int64)
def vauts(n):
    out=[]
    for perm in itertools.permutations(range(n)):
        base=[sum(((v>>i)&1)<<perm[i] for i in range(n)) for v in range(1<<n)]
        for t in range(1<<n): out.append([b^t for b in base])
    return np.array(out,dtype=np.int64)
def eauts(n):
    V=vauts(n); E=my_edges(n); N=len(E)
    lut=np.zeros((1<<n,1<<n),dtype=np.int64)
    for u in range(1<<n):
        for i in range(n):
            v=u^(1<<i); lut[u,v]=my_eid(n,u,v)
    Ea=np.array(E)
    return lut[V[:,Ea[:,0]],V[:,Ea[:,1]]]   # P[g,e] = image of edge e under g
def their_edges(n):
    # ordering used by A3's qc.edges (documented: for v, for i, if bit i clear: (v, v|1<<i))
    return [(v,v|1<<i) for v in range(1<<n) for i in range(n) if not (v>>i)&1]
def load_their(fn,n):
    d=pickle.load(open(fn,'rb')); TE=their_edges(n); N=len(TE); R=[]
    for k,(e,st) in d.items():
        w=np.frombuffer(k,dtype=np.uint64); bits=[(int(w[p>>6])>>(63-(p&63)))&1 for p in range(N)]
        x=np.zeros(N,dtype=np.uint8)
        for p in range(N):
            if bits[p]: x[my_eid(n,*TE[p])]=1
        assert x.sum()==e; R.append(x)
    return R
def c4count(n,x,S=None):
    if S is None: S=my_squares(n)
    return int(np.all(x[S]==1,axis=1).sum())
def orbit(P,x):
    im=np.zeros(P.shape,dtype=np.uint8); im[np.arange(P.shape[0])[:,None],P]=x[None,:]
    return np.unique(im,axis=0)
