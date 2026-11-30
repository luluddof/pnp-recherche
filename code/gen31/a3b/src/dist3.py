# resumable: for B orbit reps [s,e) of a Q6 list: d(B)=min |B'\B| over labelled 132-graphs B', and
# m(B)=min over ALL labelled 132-graphs A of nu(A∩B), capped: value numax+1 means >= numax+1.
# Pairs with nu <= hitmax are saved (would give big Q7 graphs).
import sys,pickle,time,numpy as np
from pairs import *; from qc import *
fn=sys.argv[1]; s0=int(sys.argv[2]); s1=int(sys.argv[3]); numax=int(sys.argv[4]); hitmax=int(sys.argv[5]); logf=sys.argv[6]
N=192; E,idx,ev,od,eo=setup(6); P=np.load('../P6.npy')
def load(fn):
    d=pickle.load(open(fn,'rb')); R=[]
    for k,(e,st) in d.items():
        w=np.frombuffer(k,dtype=np.uint64); x=np.array([(int(w[p>>6])>>(63-(p&63)))&1 for p in range(N)],dtype=np.uint8); assert x.sum()==e; R.append((e,x))
    return R
L=[]
for e,x in load('../q6orb132_good.pkl'):
    im=np.zeros(P.shape,dtype=np.uint8); im[np.arange(P.shape[0])[:,None],P]=x[None,:]; L.append(np.unique(im,axis=0))
L=np.concatenate(L); assert L.shape[0]==3375360
Lp=np.packbits(L,axis=1).view(np.uint64); Lm=to_masks(L,eo,32)
RB=load(fn)
out=open(logf,'a'); t=time.time()
for bi in range(s0,min(s1,len(RB))):
    eB,xb=RB[bi]; bp=np.packbits(xb).view(np.uint64)
    dd=int(np.bitwise_count(Lp & ~bp[None,:]).sum(1).min())
    Bm=to_masks(xb[None,:],eo,32)[0]
    nu=nu_all3(Bm,Lm,32,numax); mn=int(nu.min())
    if mn<=hitmax:
        hits=[L[j].copy() for j in np.nonzero(nu<=hitmax)[0][:50]]
        pickle.dump((xb,hits),open(f'../res/hit_{bi}.pkl','wb'))
    out.write(f'{bi} {eB} {dd} {mn} {int((nu<=hitmax).sum())}\n'); out.flush()
print('done',s0,s1,round(time.time()-t,1))
