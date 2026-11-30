import pickle,sys,numpy as np,collections
from qc import *
N=192; E,idx=eindex(6)
def load(fn):
    d=pickle.load(open(fn,'rb')); R=[]
    for k,(e,st) in d.items():
        w=np.frombuffer(k,dtype=np.uint64); x=np.array([(int(w[p>>6])>>(63-(p&63)))&1 for p in range(N)],dtype=np.uint8); R.append(x)
    return R
dirs=np.array([ (u^w).bit_length()-1 for u,w in E])
C=collections.Counter()
for x in load(sys.argv[1]):
    m=tuple(sorted(np.bincount(dirs[x==1],minlength=6))); C[m]+=1
for k,v in sorted(C.items()): print(k,v)
