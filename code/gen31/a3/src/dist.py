# for each orbit rep B in given lists (Q6 graphs), d(B)=min_{B' labelled 132-graph} |B' \ B|; then for B with d(B)>dmax,
# run full pair check against all 122 132-reps A with B over its labelled images: report min nu(A∩B).
import sys,pickle,time,numpy as np
from pairs import *; from qc import *
lists=sys.argv[1].split(','); dmax=int(sys.argv[2]); numax=int(sys.argv[3])
N=192; E,idx,ev,od,eo=setup(6); P=np.load('../P6.npy')
def load(fn):
    d=pickle.load(open(fn,'rb')); R=[]
    for k,(e,st) in d.items():
        w=np.frombuffer(k,dtype=np.uint64); x=np.array([(int(w[p>>6])>>(63-(p&63)))&1 for p in range(N)],dtype=np.uint8); R.append((e,x))
    return R
R132=load('../q6orb132_good.pkl')
L=[]
for e,x in R132:
    im=np.zeros(P.shape,dtype=np.uint8); im[np.arange(P.shape[0])[:,None],P]=x[None,:]; L.append(np.unique(im,axis=0))
L=np.concatenate(L); Lp=np.packbits(L,axis=1).view(np.uint64)  # (3.37M,3)
print('L132',L.shape,flush=True)
Am=to_masks(np.array([x for e,x in R132]),eo,32)
RB=[]; [RB.extend(load(f)) for f in lists]
print('B orbits',len(RB),flush=True)
t=time.time(); hist={}; worst=[]
for bi,(eB,xb) in enumerate(RB):
    bp=np.packbits(xb).view(np.uint64)
    dd=int(np.bitwise_count(Lp & ~bp[None,:]).sum(1).min())
    hist[dd]=hist.get(dd,0)+1
    if dd>dmax:
        im=np.zeros(P.shape,dtype=np.uint8); im[np.arange(P.shape[0])[:,None],P]=xb[None,:]; im=np.unique(im,axis=0)
        Bm=to_masks(im,eo,32); mn=99
        for ai in range(Am.shape[0]):
            nu=nu_all3(Am[ai],Bm,32,numax); mn=min(mn,int(nu.min()))
        worst.append((bi,dd,mn)); print('B',bi,'d',dd,'min nu (capped at numax+1)',mn,flush=True)
    if bi%200==0: print(bi,hist,round(time.time()-t,1),flush=True)
print('dist hist',hist); print('full-checked',len(worst),'any nu<=numax:',[w for w in worst if w[2]<=numax])
