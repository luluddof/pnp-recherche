# Own re-implementation of the GOOD case of the maximal-131 classification (some direction with both facets >=55):
# A = facet x5=0 = one of 557 Q5 reps, B = any labelled Q5 graph >=55 (x5=1), M independent in A∩B with
# |M| = 131-|A|-|B|. Keep G if maximal; check G in the known labelled set (images of A3's 2211 reps with rep facet).
import numpy as np, pickle, time, sys
from r6lib import *; from r6match import *
lr5=edge_lr(5)
L5=np.load('../L5_55.npy'); X5=np.unpackbits(L5,axis=1)[:,:80]; sz=X5.sum(1).astype(np.int64)
Bm=masks(X5,lr5,16)
d=pickle.load(open('../../a3/q5.pkl','rb')); TE=their_edges(5); R=[]
for k in (56,55):
    for c,st in d[k]:
        b=np.unpackbits(np.frombuffer(c,dtype=np.uint8))[:80]; x=np.zeros(80,dtype=np.uint8)
        for p in range(80):
            if b[p]: x[my_eid(5,*TE[p])]=1
        R.append(x)
known=set(map(bytes,np.load('../M131_repfacet.npy')))
E5=my_edges(5); S6=my_squares(6)
e0=np.array([my_eid(6,u,v) for u,v in E5]); e1=np.array([my_eid(6,u|32,v|32) for u,v in E5]); em=np.array([my_eid(6,v,v|32) for v in range(32)])
def indsets(nb,k):
    out=[]
    def rec(cand,chosen,cnt):
        if cnt==k: out.append(chosen); return
        if bin(cand).count('1')<k-cnt: return
        v=(cand&-cand).bit_length()-1
        rec(cand&~(1<<v)&~nb[v],chosen|(1<<v),cnt+1)
        rec(cand&~(1<<v),chosen,cnt)
    rec((1<<32)-1,0,0); return out
def is_maximal(G):
    s=G[:,S6].sum(2)                      # (n,240)
    closed=np.zeros_like(G)
    for q in range(4):
        m=(s==3)&(G[:,S6[:,q]]==0)
        for r in range(G.shape[0]):
            closed[r,S6[m[r],q]]=1
    return np.all((G==1)|(closed==1),axis=1), np.all(s<4,axis=1)
t=time.time(); nhits=0; ng=0; nmax=0; unknown=0; seen=set()
for ai,x in enumerate(R):
    a=int(x.sum()); Am=masks(x[None,:],lr5,16)[0]
    nu=nu_many(Am,Bm,16,14,True)
    for j in np.nonzero(nu<=a+sz-99)[0]:
        nhits+=1; B=X5[j]; k=131-a-int(sz[j])
        nb=[0]*32
        for e,(u,v) in enumerate(E5):
            if x[e] and B[e]: nb[u]|=1<<v; nb[v]|=1<<u
        Ms=indsets(nb,k); assert Ms
        G=np.zeros((len(Ms),192),dtype=np.uint8); G[:,e0]=x; G[:,e1]=B
        Mb=((np.array(Ms,dtype=np.uint64)[:,None]>>np.arange(32,dtype=np.uint64)[None,:])&np.uint64(1)).astype(np.uint8)
        G[:,em]=Mb
        mx,c4f=is_maximal(G); assert c4f.all() and (G.sum(1)==131).all()
        ng+=len(G); 
        for g in G[mx]:
            kb=bytes(np.packbits(g)); nmax+=1; seen.add(kb)
            if kb not in known:
                unknown+=1; pickle.dump(g,open(f'../unknown131_{ai}_{j}_{unknown}.pkl','wb'))
    if ai%50==0: print(ai,'hits',nhits,'graphs',ng,'maximal',nmax,'distinct',len(seen),'unknown',unknown,round(time.time()-t,1),flush=True)
print('done hits',nhits,'graphs',ng,'maximal',nmax,'distinct maximal',len(seen),'UNKNOWN',unknown,round(time.time()-t,1))
pickle.dump(seen,open('../max131_good_seen.pkl','wb'))
