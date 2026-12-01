# completeness of the 122-orbit list of 132-edge (and nonexistence of >=133-edge) C4-free Q6 graphs
import numpy as np, pickle, sys
from r6lib import *; from complete import run
d=pickle.load(open('../../a3/q5.pkl','rb')); TE=their_edges(5)
R=[]
for k in (56,55):
    for c,st in d[k]:
        b=np.unpackbits(np.frombuffer(c,dtype=np.uint8))[:80]; x=np.zeros(80,dtype=np.uint8)
        for p in range(80):
            if b[p]: x[my_eid(5,*TE[p])]=1
        R.append(x)
L=np.load('../L132_packed.npy')
s0,s1=int(sys.argv[1]),int(sys.argv[2])
if len(sys.argv)>3 and sys.argv[3]=='sanity':
    # drop known graphs from orbit 0: rep 0 should become SAT if its facet is among them
    res=run(6,R[s0:s1],L[:0],132,log='../q6sanity.log')
else:
    Q4='q4' in sys.argv; EX='exact' in sys.argv
    res=run(6,R[s0:s1],L,132,exact=EX,q4=Q4,log='../q6check.log')
print('SAT count',sum(1 for r in res if r[1]))
