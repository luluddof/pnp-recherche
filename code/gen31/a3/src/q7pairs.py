# Q7 = Q6 x K2 pair search: A in orbit reps (listA), B over all labelled images of orbits in listB.
# record pairs with nu(A∩B) <= numax (i.e. alpha >= 64-numax)
import sys,pickle,time,numpy as np
from pairs import *
from qc import *
listA=sys.argv[1]; listB=sys.argv[2]; numax=int(sys.argv[3]); out=sys.argv[4]
m=6; h=32; E,idx,ev,od,eo=setup(m); N=len(E)
P=np.load('../P6.npy')
def load(fn):
    d=pickle.load(open(fn,'rb')); R=[]
    for k,(e,st) in d.items():
        w=np.frombuffer(k,dtype=np.uint64)
        x=np.array([(int(w[p>>6])>>(63-(p&63)))&1 for p in range(N)],dtype=np.uint8); assert x.sum()==e
        R.append((e,x))
    return R
RA=[]; [RA.extend(load(f)) for f in listA.split(',')]
RB=[]; [RB.extend(load(f)) for f in listB.split(',')]
print('A reps',len(RA),'B orbits',len(RB),flush=True)
Am=to_masks(np.array([x for e,x in RA]),eo,h); eAs=[e for e,x in RA]
hits=[]; t=time.time(); npairs=0
for bi,(eB,xb) in enumerate(RB):
    im=np.zeros(P.shape,dtype=np.uint8); im[np.arange(P.shape[0])[:,None],P]=xb[None,:]
    im=np.unique(im,axis=0); Bm=to_masks(im,eo,h)
    for ai in range(len(RA)):
        nu=nu_all3(Am[ai],Bm,h,numax); npairs+=Bm.shape[0]
        for j in np.nonzero(nu<=numax)[0]:
            hits.append((ai,eAs[ai],bi,eB,int(nu[j]),im[j].copy()))
    if bi%5==0: print('B',bi,'pairs',npairs,'hits',len(hits),round(time.time()-t,1),flush=True)
pickle.dump((RA,hits),open(out,'wb'))
print('done pairs',npairs,'hits',len(hits),round(time.time()-t,1))
