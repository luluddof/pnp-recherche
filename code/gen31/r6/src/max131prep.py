# verify A3's maximal-131 list (2211 reps) and collect labelled images whose facet {x5=0} is one of the 557 Q5 reps
import numpy as np, pickle, time
from r6lib import *
P=eauts(6); S=my_squares(6); E6=my_edges(6)
R=load_their('../../a3/max131_all.pkl',6)
d=pickle.load(open('../../a3/q5.pkl','rb')); TE=their_edges(5); reps5=[]
for k in (56,55):
    for c,st in d[k]:
        b=np.unpackbits(np.frombuffer(c,dtype=np.uint8))[:80]; x=np.zeros(80,dtype=np.uint8)
        for p in range(80):
            if b[p]: x[my_eid(5,*TE[p])]=1
        reps5.append(x)
fix=[my_eid(6,u,v) for (u,v) in my_edges(5)]
rk={bytes(np.packbits(x)):i for i,x in enumerate(reps5)}
sq_of=[[] for _ in range(192)]
for s in S:
    for e in s: sq_of[int(e)].append(s)
def maximal(x):
    for e in range(192):
        if x[e]: continue
        if not any(all(x[f] for f in s if f!=e) for s in sq_of[e]): return False
    return True
t=time.time(); keep=[]; seen=set(); tot=0
for i,x in enumerate(R):
    assert x.sum()==131 and c4count(6,x,S)==0 and maximal(x), i
    o=orbit(P,x); tot+=len(o)
    c=bytes(np.packbits(o[np.lexsort(o.T[::-1])[0]]))
    assert c not in seen, ('dup orbit',i); seen.add(c)
    kk=np.packbits(o[:,fix],axis=1)
    sel=[j for j,kb in enumerate(map(bytes,kk)) if kb in rk]
    keep.append(np.packbits(o[sel],axis=1))
    if i%200==0: print(i,tot,round(time.time()-t,1),flush=True)
K=np.concatenate(keep); print('labelled maximal-131 total',tot,'with rep facet',len(K))
np.save('../M131_repfacet.npy',K)
