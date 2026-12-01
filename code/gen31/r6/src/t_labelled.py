import numpy as np, time, sys
from r6lib import *
t=time.time(); P=eauts(6); print('auts',P.shape, len(set(map(tuple,P[:200].tolist()))), round(time.time()-t,1))
# sanity: automorphisms map squares to squares
S=my_squares(6); Sset=set(tuple(sorted(s)) for s in S.tolist())
for g in np.random.default_rng(1).integers(0,P.shape[0],50):
    assert all(tuple(sorted(P[g][s])) in Sset for s in S.tolist())
R=load_their(sys.argv[1],6)
L=[];sizes=[]
for i,x in enumerate(R):
    assert x.sum()==132 and c4count(6,x,S)==0
    o=orbit(P,x); L.append(np.packbits(o,axis=1)); sizes.append(len(o))
L=np.concatenate(L); print('labelled',L.shape, 'distinct', len(np.unique(L,axis=0)), round(time.time()-t,1))
print('orbit sizes hist', np.unique(46080//np.array(sizes),return_counts=True))
np.save('../L132_packed.npy',L)
