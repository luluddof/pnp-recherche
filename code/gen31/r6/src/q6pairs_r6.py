# Own re-implementation of the good case of the Q6 classification (132 edges, and >=133):
# good case = some direction (WLOG 5) whose two facets both have >=55 edges. A = facet x5=0 (one of 557 reps), B = facet
# x5=1 (any labelled Q5 graph >=55), M = direction-5 edges = independent set of A∩B (Q5 = bipartite, alpha = 32 - nu).
# Hit iff |A|+|B|+alpha >= 132  <=> nu <= |A|+|B|-100.  Then enumerate all M and check membership in the known list.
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
t=time.time(); hits=[]
for ai,x in enumerate(R):
    a=int(x.sum()); Am=masks(x[None,:],lr5,16)[0]
    nu=nu_many(Am,Bm,16,13,True); assert nu.min()>=0
    h=np.nonzero(nu<=a+sz-100)[0]
    for j in h: hits.append((ai,int(j),int(nu[j])))
    if ai%50==0: print(ai,len(hits),round(time.time()-t,1),flush=True)
print('hits',len(hits),'with nu<=|A|+|B|-101 (would give >=133):',sum(1 for ai,j,n in hits if n<=int(R[ai].sum())+sz[j]-101))
pickle.dump((hits,),open('../q6hits_r6.pkl','wb'))
