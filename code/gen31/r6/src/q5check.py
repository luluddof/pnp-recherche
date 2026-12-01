import numpy as np, pickle, sys
from r6lib import *; from complete import run
# A3's Q5 list (q5.pkl: their Q5 edge order, unpackbits) -> my indexing, expanded under my Aut(Q5)
d=pickle.load(open('../../a3/q5.pkl','rb')); TE=their_edges(5); P=eauts(5); S=my_squares(5)
L=[]
for k in d:
    for c,st in d[k]:
        b=np.unpackbits(np.frombuffer(c,dtype=np.uint8))[:80]; x=np.zeros(80,dtype=np.uint8)
        for p in range(80):
            if b[p]: x[my_eid(5,*TE[p])]=1
        assert x.sum()==k and c4count(5,x,S)==0
        L.append(np.packbits(orbit(P,x),axis=1))
L=np.concatenate(L); print('labelled Q5 >=55:',len(L),len(np.unique(L,axis=0)))
np.save('../L5_55.npy',L)
reps=pickle.load(open('../q4reps.pkl','rb'))
R=[x for k in (24,23,22) for x in reps[k]]
res=run(5,R,L,55,log='../q5check.log')
print('SAT count',sum(1 for r in res if r[1]))
