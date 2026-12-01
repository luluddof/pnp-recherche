# own re-run of step 9a pair search: A over reps of set SA, B over all labelled images of set SB (maximal 131-graphs);
# profile filter a_k+b_k>=43 for all 6 directions; hit iff nu(A∩B)<=21.
import numpy as np, sys, time, pickle
from r6lib import *; from r6match import *
R=load_their('/tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/a3/max131_all.pkl',6)
ref={int(l.split()[0]):(int(l.split()[2]),int(l.split()[3])) for l in open('/home/user/pnp-recherche/code/gen31/a3b/res/dist131_all.txt')}
which=sys.argv[1]
if which=='TxD2':
    SA=[i for i in ref if ref[i][1]<=23]; SB=[i for i in ref if ref[i][0]==2]
else:  # DxD sample: args seed nA nB
    rng=np.random.default_rng(int(sys.argv[2])); D=[i for i in ref if ref[i][0]>=3]
    SA=sorted(rng.choice(D,int(sys.argv[3]),replace=False).tolist()); SB=sorted(rng.choice(D,int(sys.argv[4]),replace=False).tolist())
print(which,'|SA|',len(SA),'|SB|',len(SB),flush=True)
P=eauts(6); lr=edge_lr(6); E=my_edges(6)
D1=np.zeros((192,6),dtype=np.int64)
for e,(u,v) in enumerate(E): D1[e,(u^v).bit_length()-1]=1
Ax=np.array([R[i] for i in SA]); Am=masks(Ax,lr,32); Ap=Ax.astype(np.int64)@D1
t=time.time(); npairs=0; nf=0; hits=[]; minnu=99
for bj,bi in enumerate(SB):
    o=orbit(P,R[bi]); Bm=masks(o,lr,32); Bp=o.astype(np.int64)@D1
    for a in range(len(SA)):
        sel=np.nonzero(np.all(Bp+Ap[a][None,:]>=43,axis=1))[0]; npairs+=len(o); nf+=len(sel)
        if len(sel)==0: continue
        nu=nu_many(Am[a],Bm[sel],32,22,True); assert nu.min()>=0
        minnu=min(minnu,int(nu.min()))
        for j in np.nonzero(nu<=21)[0]: hits.append((SA[a],bi,o[sel[j]].copy()))
    if bj%100==0: print(bj,len(SB),npairs,nf,'hits',len(hits),'minnu(capped 22) so far',minnu,round(time.time()-t,1),flush=True)
print('done',which,'pairs',npairs,'filtered',nf,'hits',len(hits),'min nu among filtered (cap 22)',minnu,round(time.time()-t,1))
pickle.dump(hits,open(f'../pp131_r6_{which}.pkl','wb'))
