# Q5 = Q4 x K2: all Q5 C4-free graphs with >= T edges whose min-M dim has |M|<=Mmax, from Q4 reps (A>=Amin) and labelled B>=Bmin
import sys,pickle,time,numpy as np,collections
from pairs import *; from qc import *; from canon_nb import *
T=int(sys.argv[1]); Mmax=int(sys.argv[2]); Amin=int(sys.argv[3]); Bmin=int(sys.argv[4]); out=sys.argv[5]
m=4; h=8; Es,idxs,ev,od,eo=setup(m); Ns=len(Es)
n=5; H=16; E,idx,S=squares(n); N=len(E)
side0=np.array([idx[(u,w)] for (u,w) in Es]); side1=np.array([idx[(u+H,w+H)] for (u,w) in Es]); Mv=np.array([idx[(v,v+H)] for v in range(H)])
P5=vperm_to_eperm(5,vautos(5))
L=pickle.load(open('../q4.pkl','rb'))
RA=[]
for k in sorted(L,reverse=True):
    if k>=Amin:
        for c,st in L[k]: RA.append((k,np.unpackbits(np.frombuffer(c,dtype=np.uint8))[:Ns]))
XB=np.load(f'../q4lab_ge{Bmin}.npy'); eB=XB.sum(1); Bm=to_masks(XB,eo,h)
print('A',len(RA),'B',XB.shape,flush=True)
def indsets(adj,nv,need):
    res=[]
    def rec(i,cur,size,banned):
        if size+(nv-i)<need: return
        if i==nv: res.append(cur); return
        rec(i+1,cur,size,banned)
        if not banned>>i&1: rec(i+1,cur|1<<i,size+1,banned|adj[i])
    rec(0,0,0,0); return res
found={}; t=time.time(); ng=0
for ai,(kA,xa) in enumerate(RA):
    Am=to_masks(xa[None,:],eo,h)[0]
    sel=np.nonzero((eB<=kA)&(eB>=T-Mmax-kA))[0]
    for kB in sorted(set(eB[sel].tolist())):
        idxB=sel[eB[sel]==kB]
        need=max(T-kA-kB,0)
        nu=nu_all3(Am,Bm[idxB],h,H-need)
        for j in idxB[np.nonzero(nu<=H-need)[0]]:
            xb=XB[j]; C=xa&xb; adj=[0]*H
            for e in np.nonzero(C)[0]:
                u,w=Es[e]; adj[u]|=1<<w; adj[w]|=1<<u
            for I in indsets(adj,H,need):
                if bin(I).count('1')>Mmax: continue
                y=np.zeros(N,dtype=np.uint8); y[side0]=xa; y[side1]=xb
                for v in range(H):
                    if I>>v&1: y[Mv[v]]=1
                ng+=1
                b,st=canon_words(y,P5); key=b.tobytes()
                if key not in found: found[key]=(int(y.sum()),st)
    print('A',ai,kA,'graphs',ng,'orbits',len(found),round(time.time()-t,1),flush=True)
pickle.dump(found,open(out,'wb'))
print('done',collections.Counter(v[0] for v in found.values()))
