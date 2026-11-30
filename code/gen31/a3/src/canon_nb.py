import numpy as np, numba
@numba.njit(cache=True)
def canon_words(x,P):
    """x: uint8 0/1 array length N; P: (G,N) edge perms (image index of edge e). returns lexmax image as uint64 words (MSB-first per word), stab count"""
    G,N=P.shape; W=(N+63)//64
    best=np.zeros(W,dtype=np.uint64); cnt=0
    img=np.zeros(W,dtype=np.uint64)
    for g in range(G):
        for w in range(W): img[w]=0
        for e in range(N):
            if x[e]:
                p=P[g,e]; img[p>>6]|=np.uint64(1)<<np.uint64(63-(p&63))
        cmp=0
        for w in range(W):
            if img[w]!=best[w]:
                cmp=1 if img[w]>best[w] else -1
                break
        if cmp>0:
            for w in range(W): best[w]=img[w]
            cnt=1
        elif cmp==0: cnt+=1
    return best,cnt
def words_to_bits(best,N):
    out=np.zeros(N,dtype=np.uint8)
    for p in range(N):
        out[p]=(int(best[p>>6])>>(63-(p&63)))&1
    return out
