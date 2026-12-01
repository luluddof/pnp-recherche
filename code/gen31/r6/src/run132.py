# independent (132,132): for each of the 122 reps A and all 3,375,360 labelled B: nu(A∩B) (cap 24)
import numpy as np, time, sys
from r6lib import *; from r6match import *
lr=edge_lr(6)
L=np.load('../L132_packed.npy'); n=L.shape[0]
Bm=np.zeros((n,32),dtype=np.uint64)
for s in range(0,n,200000):
    Bm[s:s+200000]=masks(np.unpackbits(L[s:s+200000],axis=1)[:,:192],lr,32)
np.save('../Bm132.npy',Bm)
R=load_their('../../a3/q6orb132_good.pkl',6)
t=time.time(); out=open('../res132.txt','w')
gmin=99
for i,x in enumerate(R):
    Am=masks(x[None,:],lr,32)[0]
    nu=nu_many(Am,Bm,32,24,True)
    assert nu.min()>=0
    mn=int(nu.min()); gmin=min(gmin,mn)
    out.write(f'{i} min {mn} n_at_min {int((nu==mn).sum())} n24 {int((nu==24).sum())}\n'); out.flush()
    print(i,mn,round(time.time()-t,1),flush=True)
print('GLOBAL MIN',gmin); out.write(f'GLOBAL MIN {gmin}\n')
