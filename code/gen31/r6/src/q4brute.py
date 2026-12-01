# all labelled C4-free subgraphs of Q4 with >=20 edges, by exhaustive scan of 2^32 edge subsets (own code)
import numpy as np, numba, time
from r6lib import *
S=my_squares(4); sqm=np.array([sum(1<<int(e) for e in s) for s in S],dtype=np.uint64)
@numba.njit(cache=True)
def scan(sqm,minE):
    out=[]
    for m in range(1<<32):
        x=np.uint64(m)
        # popcount
        c=0; y=m
        while y: y&=y-1; c+=1
        if c<minE: continue
        ok=True
        for s in sqm:
            if (x&s)==s: ok=False; break
        if ok: out.append(m)
    return out
t=time.time(); res=np.array(scan(sqm,20),dtype=np.uint64); print('found',len(res),round(time.time()-t,1))
X=((res[:,None]>>np.arange(32,dtype=np.uint64)[None,:])&np.uint64(1)).astype(np.uint8)
cnt=X.sum(1); print({int(k):int((cnt==k).sum()) for k in np.unique(cnt)})
P=eauts(4); reps={}
seen=set()
for i in np.argsort(-cnt,kind='stable'):
    key=X[i].tobytes()
    if key in seen: continue
    o=orbit(P,X[i]); 
    for r in o: seen.add(r.tobytes())
    reps.setdefault(int(cnt[i]),[]).append(X[i])
print({k:len(v) for k,v in reps.items()})
pickle.dump(reps,open('../q4reps.pkl','wb'))
