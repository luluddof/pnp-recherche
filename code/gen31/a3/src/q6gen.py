# from Q6 pair hits, build all Q6 graphs with total >= T, canonicalize under Aut(Q6), dedupe
import sys,pickle,time,numpy as np
from qc import *; from canon_nb import *
T=int(sys.argv[1]); hits=pickle.load(open(sys.argv[2],'rb')); out=sys.argv[3]
n=6; h=32; E,idx,S=squares(n); N=len(E); Es,idxs=eindex(n-1)
side0=np.array([idx[(u,w)] for (u,w) in Es]); side1=np.array([idx[(u+h,w+h)] for (u,w) in Es]); Mv=np.array([idx[(v,v+h)] for v in range(h)])
P=np.load('../P6.npy')
def indsets(adj,need):
    # all independent sets (as bitmask) of size>=need in graph on h vertices (adj list of bitmasks)
    res=[]
    def rec(i,cur,size,banned):
        if size+(h-i)<need: return
        if i==h:
            res.append(cur); return
        # exclude i
        rec(i+1,cur,size,banned)
        if not banned>>i&1:
            rec(i+1,cur|1<<i,size+1,banned|adj[i])
    rec(0,0,0,0); return res
found={}; t=time.time(); ngraphs=0
for hi,(kA,ai,kB,j,alpha,xa,xb) in enumerate(hits):
    need=T-kA-kB
    C=xa&xb
    adj=[0]*h
    for e in np.nonzero(C)[0]:
        u,w=Es[e]; adj[u]|=1<<w; adj[w]|=1<<u
    for I in indsets(adj,max(need,0)):
        y=np.zeros(N,dtype=np.uint8); y[side0]=xa; y[side1]=xb
        for v in range(h):
            if I>>v&1: y[Mv[v]]=1
        ngraphs+=1
        b,st=canon_words(y,P); key=b.tobytes()
        if key not in found: found[key]=(int(y.sum()),st)
    if hi%200==0: print(hi,len(hits),ngraphs,len(found),round(time.time()-t,1),flush=True)
pickle.dump(found,open(out,'wb'))
import collections
print('done graphs',ngraphs,'orbits',collections.Counter(v[0] for v in found.values()))
