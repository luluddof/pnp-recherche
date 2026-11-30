import pickle,numpy as np
from qc import *
N6=192; E6,idx6=eindex(6); E5,idx5=eindex(5); P=np.load('../P6.npy')
d=pickle.load(open('../q6orb132_good.pkl','rb')); R=[]
for kk_,(e,st) in d.items():
    w=np.frombuffer(kk_,dtype=np.uint64); R.append(np.array([(int(w[p>>6])>>(63-(p&63)))&1 for p in range(N6)],dtype=np.uint8))
L=[];orb=[]
for i,x in enumerate(R):
    im=np.zeros(P.shape,dtype=np.uint8); im[np.arange(P.shape[0])[:,None],P]=x[None,:]; u=np.unique(im,axis=0); L.append(u); orb+= [i]*len(u)
L=np.concatenate(L); orb=np.array(orb)
half0=np.array([e for e,(u,v) in enumerate(E6) if u<32 and v<32])
keys=np.ascontiguousarray(np.packbits(L[:,half0],axis=1)); kv=keys.view(np.dtype((np.void,10)))[:,0]
from collections import defaultdict
idxd=defaultdict(list)
for i,kx in enumerate(kv.tolist()): idxd[kx].append(i)
def compress(u,k): return (u&((1<<k)-1))|((u>>(k+1))<<k)
tot=0; tot_ord=0; per=[]
for ai,x in enumerate(R):
    s_=0; so=0
    for k in range(6):
        for c in range(2):
            X=np.zeros(80,dtype=np.uint8)
            for e,(u,v) in enumerate(E6):
                if x[e] and ((u>>k)&1)==c and ((v>>k)&1)==c: X[idx5[(compress(u,k),compress(v,k))]]=1
            cand=idxd.get(np.packbits(X).tobytes(),[])
            s_+=len(cand); so+=int(np.sum(orb[cand]>=ai))
    per.append((ai,s_,so)); tot+=s_; tot_ord+=so
print('total',tot,'with ordering',tot_ord)
print(per)
pickle.dump(per,open('../res/count_two.pkl','wb'))
