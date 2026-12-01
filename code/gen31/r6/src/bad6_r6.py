# Own encoding of the Q6 "bad case" (132 edges, no direction with both facets >=55 => every direction: m_j=22, facets {56,54}).
# WLOG facet x5=0 = a 56-rep (11), facet x5=1 = 54, m_5 = 22.  Expect UNSAT for all 11.
import numpy as np, pickle, time
from r6lib import *
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from pysat.solvers import Solver
d=pickle.load(open('../../a3/q5.pkl','rb')); TE=their_edges(5); R=[]
for c,st in d[56]:
    b=np.unpackbits(np.frombuffer(c,dtype=np.uint8))[:80]; x=np.zeros(80,dtype=np.uint8)
    for p in range(80):
        if b[p]: x[my_eid(5,*TE[p])]=1
    R.append(x)
E=my_edges(6); S=my_squares(6); N=192
def facet(j,b): return [e+1 for e,(u,v) in enumerate(E) if (u^v)!=(1<<j) and ((u>>j)&1)==b]
def dirn(j): return [e+1 for e,(u,v) in enumerate(E) if (u^v)==(1<<j)]
fix=[my_eid(6,u,v) for u,v in my_edges(5)]
for ri,x in enumerate(R):
    t=time.time(); pool=IDPool(start_from=N+1); enc=EncType.seqcounter
    cls=[[-(int(e)+1) for e in s] for s in S]
    for i,e in enumerate(fix): cls.append([e+1] if x[i] else [-(e+1)])
    cls+=CardEnc.equals(list(range(1,N+1)),bound=132,vpool=pool,encoding=enc).clauses
    for j in range(6):
        cls+=CardEnc.equals(dirn(j),bound=22,vpool=pool,encoding=enc).clauses
        s_=pool.id(('s',j))
        for b,(hi,lo) in ((0,(56,54)),(1,(54,56))):
            pass
        # s_ true: facet(j,0)=56, facet(j,1)=54 ; s_ false: facet(j,0)=54, facet(j,1)=56
        for cl in CardEnc.equals(facet(j,0),bound=56,vpool=pool,encoding=enc).clauses: cls.append(cl+[-s_])
        for cl in CardEnc.equals(facet(j,1),bound=54,vpool=pool,encoding=enc).clauses: cls.append(cl+[-s_])
        for cl in CardEnc.equals(facet(j,0),bound=54,vpool=pool,encoding=enc).clauses: cls.append(cl+[s_])
        for cl in CardEnc.equals(facet(j,1),bound=56,vpool=pool,encoding=enc).clauses: cls.append(cl+[s_])
    s=Solver(name='glucose4',bootstrap_with=cls); r=s.solve(); s.delete()
    print('rep',ri,'SAT' if r else 'UNSAT',round(time.time()-t,1),flush=True)
