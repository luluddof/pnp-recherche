# (131,131) case: A, B maximal-131 Q6 graphs, need nu(A∩B)<=21 AND (case m_min=43) a_k+b_k>=43 for all 6 Q6-directions k.
# A over orbit reps in Aset, B over all labelled images of orbits in Bset (filtered by the profile condition).
# args: Aset-file Bset-file out-file   (set files: whitespace-separated orbit indices into max131_all.pkl)
import sys,pickle,time,numpy as np
from pairs import *; from qc import *
Aset=[int(t) for t in open(sys.argv[1]).read().split()]; Bset=[int(t) for t in open(sys.argv[2]).read().split()]; outf=sys.argv[3]
N=192; E,idx,ev,od,eo=setup(6); P=np.load('../P6.npy')
dirs=np.array([(u^w).bit_length()-1 for u,w in E])
D1=np.zeros((N,6),dtype=np.int64); D1[np.arange(N),dirs]=1
def load(fn):
    d=pickle.load(open(fn,'rb')); R=[]
    for k,(e,st) in d.items():
        w=np.frombuffer(k,dtype=np.uint64); x=np.array([(int(w[p>>6])>>(63-(p&63)))&1 for p in range(N)],dtype=np.uint8); assert x.sum()==e; R.append(x)
    return R
R=load('../max131_all.pkl')
Ax=np.array([R[i] for i in Aset]); Am=to_masks(Ax,eo,32); Aprof=Ax.astype(np.int64)@D1
t=time.time(); hits=[]; npairs=0; nfilt=0
for bj,bi in enumerate(Bset):
    xb=R[bi]; im=np.zeros(P.shape,dtype=np.uint8); im[np.arange(P.shape[0])[:,None],P]=xb[None,:]; im=np.unique(im,axis=0)
    Bm=to_masks(im,eo,32); Bprof=im.astype(np.int64)@D1
    for ai in range(len(Aset)):
        sel=np.nonzero(np.all(Bprof>=43-Aprof[ai][None,:],axis=1))[0]
        npairs+=im.shape[0]; nfilt+=len(sel)
        if len(sel)==0: continue
        nu=nu_all3(Am[ai],Bm[sel],32,21)
        for j in np.nonzero(nu<=21)[0]: hits.append((Aset[ai],bi,int(nu[j]),im[sel[j]].copy()))
    if bj%20==0: print('B',bj,len(Bset),'pairs',npairs,'after profile filter',nfilt,'hits',len(hits),round(time.time()-t,1),flush=True)
pickle.dump(hits,open(outf,'wb'))
print('done pairs',npairs,'filtered',nfilt,'hits',len(hits),round(time.time()-t,1),flush=True)
