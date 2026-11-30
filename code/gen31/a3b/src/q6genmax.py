# from Q6 pair hits, build Q6 graphs with EXACTLY T edges that are maximal (non-extendable); canonicalize, dedupe
import sys,pickle,time,numpy as np,collections
from qc import *; from canon_nb import *
T=int(sys.argv[1]); hits=pickle.load(open(sys.argv[2],"rb")); out=sys.argv[3]; hits=hits[int(sys.argv[4]):int(sys.argv[5])]
n=6; h=32; E,idx,S=squares(n); N=len(E); Es,idxs=eindex(n-1)
SQ=np.array(S); inc=np.zeros((N,5),dtype=np.int64); c=[0]*N
for si,s in enumerate(S):
    for e in s: inc[e,c[e]]=si; c[e]+=1
side0=np.array([idx[(u,w)] for (u,w) in Es]); side1=np.array([idx[(u+h,w+h)] for (u,w) in Es]); Mv=np.array([idx[(v,v+h)] for v in range(h)])
P=np.load('../P6.npy')
def ismax(y):
    cnt=y[SQ].sum(1)
    return bool(np.all(y.astype(bool)|np.any(cnt[inc]==3,axis=1)))
def indsets_exact(adj,need):
    res=[]
    def rec(i,cur,size,banned):
        if size==need: res.append(cur); return
        if size+(h-i)<need: return
        if not banned>>i&1: rec(i+1,cur|1<<i,size+1,banned|adj[i])
        rec(i+1,cur,size,banned)
    rec(0,0,0,0); return res
found={}; t=time.time(); ng=0; nmax=0
for hi,(kA,ai,kB,j,alpha,xa,xb) in enumerate(hits):
    need=T-kA-kB
    C=xa&xb; adj=[0]*h
    for e in np.nonzero(C)[0]:
        u,w=Es[e]; adj[u]|=1<<w; adj[w]|=1<<u
    base=np.zeros(N,dtype=np.uint8); base[side0]=xa; base[side1]=xb
    for I in indsets_exact(adj,need):
        y=base.copy()
        for v in range(h):
            if I>>v&1: y[Mv[v]]=1
        ng+=1
        if not ismax(y): continue
        nmax+=1
        b,st=canon_words(y,P); key=b.tobytes()
        if key not in found: found[key]=(int(y.sum()),st)
    if hi%500==0: print(hi,len(hits),ng,nmax,len(found),round(time.time()-t,1),flush=True)
pickle.dump(found,open(out,'wb'))
print('done graphs',ng,'maximal',nmax,'orbits',len(found),collections.Counter(v[0] for v in found.values()))
