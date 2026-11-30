# enumerate Aut(Q_n)-orbits of C4-free subgraphs with exactly k edges, k from max down to kmin
import sys,time,pickle,numpy as np
from qc import *
from pysat.card import CardEnc,EncType
from pysat.formula import IDPool
from pysat.solvers import Solver
n=int(sys.argv[1]); kmax=int(sys.argv[2]); kmin=int(sys.argv[3]); out=sys.argv[4]
E,idx,S=squares(n); N=len(E); P=autos(n); print('aut',P.shape,flush=True)
res={}
blocks=[]
for k in range(kmax,kmin-1,-1):
    pool=IDPool(start_from=N+1)
    cls=[[-(a+1),-(b+1),-(c+1),-(d+1)] for a,b,c,d in S]
    cls+=CardEnc.atleast(list(range(1,N+1)),bound=k,vpool=pool,encoding=EncType.seqcounter).clauses
    s=Solver(name='cadical195',bootstrap_with=cls)
    for b in blocks: s.add_clause(b)
    reps=[]; t=time.time()
    while s.solve():
        m=s.get_model(); x=np.array([1 if m[i]>0 else 0 for i in range(N)],dtype=np.uint8)
        assert x.sum()==k
        c,stab,imgs=canon(P,x)
        reps.append((c,stab))
        u=np.unique(np.packbits(imgs,axis=1),axis=0)
        for row in np.unpackbits(u,axis=1)[:,:N]:
            b=[-(int(i)+1) for i in np.nonzero(row)[0]]
            s.add_clause(b); blocks.append(b)
        if len(reps)%50==0: print(k,len(reps),round(time.time()-t,1),flush=True)
    s.delete()
    res[k]=reps
    print('k',k,'orbits',len(reps),'labelled',sum(P.shape[0]//st for _,st in reps),round(time.time()-t,1),flush=True)
    pickle.dump(res,open(out,'wb'))
