import pickle,numpy as np,collections,sys
from qc import *
n=int(sys.argv[2]); E,idx=eindex(n); N=len(E)
def bits(k):
    w=np.frombuffer(k,dtype=np.uint64); return np.array([(int(w[p>>6])>>(63-(p&63)))&1 for p in range(N)],dtype=np.uint8)
def profile(y):
    pr=[]
    for j in range(n):
        f0=sum(y[k] for k,(u,w) in enumerate(E) if (u^w)!=(1<<j) and not (u>>j)&1)
        f1=sum(y[k] for k,(u,w) in enumerate(E) if (u^w)!=(1<<j) and (u>>j)&1)
        mm=sum(y[k] for k,(u,w) in enumerate(E) if (u^w)==(1<<j))
        pr.append((max(f0,f1),min(f0,f1),mm))
    return tuple(sorted(pr,reverse=True))
if __name__=='__main__':
    f=pickle.load(open(sys.argv[1],'rb'))
    c=collections.Counter(profile(bits(k)) for k in f); 
    for p,v in sorted(c.items()): print(v,p)
