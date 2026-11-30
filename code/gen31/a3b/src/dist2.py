# resumable: for B orbit reps [s,e) of max131 list: d(B) and, if d>2, min over ALL labelled 132-graphs A of nu(A∩B) (capped)
import sys,pickle,time,numpy as np
from pairs import *; from qc import *
fn=sys.argv[1]; s0=int(sys.argv[2]); s1=int(sys.argv[3]); dmax=int(sys.argv[4]); numax=int(sys.argv[5]); logf=sys.argv[6]
N=192; E,idx,ev,od,eo=setup(6); P=np.load('../P6.npy')
def load(fn):
    d=pickle.load(open(fn,'rb')); R=[]
    for k,(e,st) in d.items():
        w=np.frombuffer(k,dtype=np.uint64); x=np.array([(int(w[p>>6])>>(63-(p&63)))&1 for p in range(N)],dtype=np.uint8); R.append((e,x))
    return R
L=[]
for e,x in load('../q6orb132_good.pkl'):
    im=np.zeros(P.shape,dtype=np.uint8); im[np.arange(P.shape[0])[:,None],P]=x[None,:]; L.append(np.unique(im,axis=0))
L=np.concatenate(L); Lp=np.packbits(L,axis=1).view(np.uint64); Lm=to_masks(L,eo,32); del L
RB=load(fn)
out=open(logf,'a'); t=time.time()
for bi in range(s0,min(s1,len(RB))):
    eB,xb=RB[bi]; bp=np.packbits(xb).view(np.uint64)
    dd=int(np.bitwise_count(Lp & ~bp[None,:]).sum(1).min())
    mn=-1
    if dd>dmax:
        Bm=to_masks(xb[None,:],eo,32)[0]
        mn=int(nu_all3(Bm,Lm,32,numax).min())
    out.write(f'{bi} {eB} {dd} {mn}\n'); out.flush()
print('done',s0,s1,round(time.time()-t,1))
