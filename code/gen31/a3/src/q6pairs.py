import sys,pickle,time,numpy as np
from pairs import *
T=int(sys.argv[1]); Amin=int(sys.argv[2]); Bmin=int(sys.argv[3])
m=5; h=16; E,idx,ev,od,eo=setup(m); N=len(E)
Vs=vautos(m); Ps=vperm_to_eperm(m,Vs)
L=pickle.load(open(sys.argv[4] if len(sys.argv)>4 else '../q5.pkl','rb'))
reps={k:[np.unpackbits(np.frombuffer(c,dtype=np.uint8))[:N] for c,st in v] for k,v in L.items()}
lab={}
for k,R in reps.items():
    if k<Bmin: continue
    allimgs=[]
    for x in R:
        im=np.zeros(Ps.shape,dtype=np.uint8); im[np.arange(Ps.shape[0])[:,None],Ps]=x[None,:]
        allimgs.append(np.unique(im,axis=0))
    lab[k]=np.concatenate(allimgs); print('labelled',k,lab[k].shape[0],flush=True)
labm={k:to_masks(v,eo,h) for k,v in lab.items()}
t=time.time(); hits=[]
for kA in sorted(reps,reverse=True):
    if kA<Amin: continue
    Am=to_masks(np.array(reps[kA]),eo,h)
    for ai in range(Am.shape[0]):
        for kB in labm:
            if kB>kA or kA+kB+32<T: continue
            need=T-kA-kB
            nu=nu_all3(Am[ai],labm[kB],h,32-need)
            ok=np.nonzero(32-nu>=need)[0]
            for j in ok: hits.append((kA,ai,kB,int(j),int(32-nu[j]),reps[kA][ai].copy(),lab[kB][j].copy()))
    print('kA',kA,'hits so far',len(hits),round(time.time()-t,1),flush=True)
pickle.dump(hits,open(f'../q6hits_T{T}.pkl','wb'))
