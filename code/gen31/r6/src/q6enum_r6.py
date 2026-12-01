# For every good-case hit: enumerate all independent sets M of size 132-|A|-|B| in A∩B, build G, check G is C4-free with
# 132 edges and G is in the known labelled list (L132). Report unknown graphs.
import numpy as np, pickle, time, sys
from r6lib import *
(hits,)=pickle.load(open('../q6hits_r6.pkl','rb'))
L5=np.load('../L5_55.npy'); X5=np.unpackbits(L5,axis=1)[:,:80]
d=pickle.load(open('../../a3/q5.pkl','rb')); TE=their_edges(5); R=[]
for k in (56,55):
    for c,st in d[k]:
        b=np.unpackbits(np.frombuffer(c,dtype=np.uint8))[:80]; x=np.zeros(80,dtype=np.uint8)
        for p in range(80):
            if b[p]: x[my_eid(5,*TE[p])]=1
        R.append(x)
known=set(map(bytes,np.load('../L132_packed.npy')))
E5=my_edges(5); S6=my_squares(6)
e0=[my_eid(6,u,v) for u,v in E5]; e1=[my_eid(6,u|32,v|32) for u,v in E5]; em=[my_eid(6,v,v|32) for v in range(32)]
def indsets(nb,k):
    out=[]
    def rec(cand,chosen,cnt):
        if cnt==k: out.append(chosen); return
        if bin(cand).count('1')<k-cnt: return
        v=(cand&-cand).bit_length()-1
        rec(cand&~(1<<v)&~nb[v],chosen|(1<<v),cnt+1)   # take v
        rec(cand&~(1<<v),chosen,cnt)                    # skip v
    rec((1<<32)-1,0,0); return out
t=time.time(); ngraphs=0; unknown=0; seen=set()
for hi,(ai,j,nu) in enumerate(hits):
    A=R[ai]; B=X5[j]; k=132-int(A.sum())-int(B.sum())
    nb=[0]*32
    for e,(u,v) in enumerate(E5):
        if A[e] and B[e]: nb[u]|=1<<v; nb[v]|=1<<u
    Ms=indsets(nb,k)
    assert len(Ms)>0, 'hit without M?'
    for Mm in Ms:
        g=np.zeros(192,dtype=np.uint8); g[e0]=A; g[e1]=B
        for v in range(32):
            if (Mm>>v)&1: g[em[v]]=1
        ngraphs+=1
        kb=bytes(np.packbits(g))
        if kb not in known:
            unknown+=1; print('UNKNOWN graph', ai,j,'edges',g.sum(),'C4',c4count(6,g,S6),flush=True)
            pickle.dump(g,open(f'../unknown132_{ai}_{j}_{unknown}.pkl','wb'))
        seen.add(kb)
    if hi%2000==0: print(hi,len(hits),ngraphs,len(seen),round(time.time()-t,1),flush=True)
print('done hits',len(hits),'graphs',ngraphs,'distinct',len(seen),'unknown',unknown)
