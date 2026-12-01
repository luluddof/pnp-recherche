# own recomputation of d(B) (all 2211 maximal-131 orbits) and m(B)=min_A nu(A∩B) (cap 24) on a sample
import numpy as np, sys, time
from r6lib import *; from r6match import *
R=load_their('/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/a3/max131_all.pkl',6)
ref={int(l.split()[0]):(int(l.split()[2]),int(l.split()[3])) for l in open('/home/user/pnp-recherche/code/gen31/a3b/res/dist131_all.txt')}
L=np.load('/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/r6/L132_packed.npy'); Lw=L.view('>u8') if False else None
X=np.unpackbits(L,axis=1)[:,:192]
# d(B) via popcount of A' & ~B over 192 bits, using packed bytes
Lp=np.ascontiguousarray(np.concatenate([L,np.zeros((L.shape[0],0),dtype=np.uint8)],axis=1)).view(np.uint64)  # 24 bytes = 3 words
mode=sys.argv[1]
if mode=='d':
    bad=0
    for i,x in enumerate(R):
        bp=np.packbits(x).view(np.uint64)
        dd=int(np.bitwise_count(Lp & ~bp[None,:]).sum(1).min())
        if dd!=ref[i][0]: bad+=1; print('d mismatch',i,dd,ref[i])
    print('d checked',len(R),'mismatches',bad)
else:
    Bm=np.load('/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/r6/Bm132.npy'); lr=edge_lr(6)
    rng=np.random.default_rng(int(sys.argv[2])); nrand=int(sys.argv[3])
    T=[i for i in ref if ref[i][1]==23]; others=[i for i in ref if ref[i][1]!=23]
    sample=T+sorted(rng.choice(others,nrand,replace=False).tolist())
    t=time.time(); bad=0
    for i in sample:
        Am=masks(R[i][None,:],lr,32)[0]
        nu=nu_many(Am,Bm,32,24,True); mn=int(nu.min())
        if mn!=ref[i][1]: bad+=1
        print(i,'m',mn,'ref',ref[i],'n_at_min',int((nu==mn).sum()),round(time.time()-t,1),flush=True)
    print('m checked',len(sample),'mismatches',bad)
