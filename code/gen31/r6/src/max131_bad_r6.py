# Own encoding, BAD case of maximal-131 classification: no direction with both facets >=55 => every direction has a facet
# <=54, all m_j>=21, some m_j=21 with facets (56,54). WLOG: x5=0 facet = 56-rep, x5=1 facet = 54, m_5=21.
# Constraints: C4-free, |G|=131, maximal, every direction j has facet(j,0)<=54 or facet(j,1)<=54.
# Block every known labelled maximal-131 graph with this x5=0 facet. Expect UNSAT. 'sanity' = no blocking (expect SAT).
import numpy as np, pickle, time, sys
from r6lib import *
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from pysat.solvers import Solver
SAN='sanity' in sys.argv
d=pickle.load(open('../../a3/q5.pkl','rb')); TE=their_edges(5); R=[]
for c,st in d[56]:
    b=np.unpackbits(np.frombuffer(c,dtype=np.uint8))[:80]; x=np.zeros(80,dtype=np.uint8)
    for p in range(80):
        if b[p]: x[my_eid(5,*TE[p])]=1
    R.append(x)
E=my_edges(6); S=my_squares(6); N=192
def facet(j,b): return [e+1 for e,(u,v) in enumerate(E) if (u^v)!=(1<<j) and ((u>>j)&1)==b]
def dirn(j): return [e+1 for e,(u,v) in enumerate(E) if (u^v)==(1<<j)]
fix=[my_eid(6,u,v) for u,v in my_edges(5)]; free=[e for e in range(N) if e not in set(fix)]
K=np.unpackbits(np.load('../M131_repfacet.npy'),axis=1)[:,:N]
from collections import defaultdict
idx=defaultdict(list)
for i,kb in enumerate(map(bytes,np.packbits(K[:,fix],axis=1))): idx[kb].append(i)
sq_of=defaultdict(list)
for s in S:
    for e in s: sq_of[int(e)].append([int(f) for f in s if f!=e])
ONLY=[int(a[5:]) for a in sys.argv if a.startswith("only=")]
for ri,x in enumerate(R):
    if ONLY and ri not in ONLY: continue
    t=time.time(); pool=IDPool(start_from=N+1); enc=EncType.seqcounter
    cls=[[-(int(e)+1) for e in s] for s in S]
    for i,e in enumerate(fix): cls.append([e+1] if x[i] else [-(e+1)])
    cls+=CardEnc.equals(list(range(1,N+1)),bound=131,vpool=pool,encoding=enc).clauses
    cls+=CardEnc.equals(facet(5,1),bound=54,vpool=pool,encoding=enc).clauses
    cls+=CardEnc.equals(dirn(5),bound=21,vpool=pool,encoding=enc).clauses
    for j in range(5):
        s_=pool.id(('s',j))
        for cl in CardEnc.atmost(facet(j,0),bound=54,vpool=pool,encoding=enc).clauses: cls.append(cl+[-s_])
        for cl in CardEnc.atmost(facet(j,1),bound=54,vpool=pool,encoding=enc).clauses: cls.append(cl+[s_])
    for e in range(N):
        cl=[e+1]
        for o in sq_of[e]:
            y=pool.id(('c',e,tuple(o))); cl.append(y); cls+=[[-y,f+1] for f in o]
        cls.append(cl)
    kn=[] if SAN else idx.get(bytes(np.packbits(x)),[])
    for i in kn: cls.append([(-(e+1) if K[i][e] else e+1) for e in free])
    s=Solver(name='glucose4',bootstrap_with=cls); r=s.solve()
    msg=f'rep {ri} blocked {len(kn)} -> {"SAT" if r else "UNSAT"} {round(time.time()-t,1)}s'
    if r:
        m=s.get_model(); g=np.array([1 if m[e]>0 else 0 for e in range(N)],dtype=np.uint8)
        msg+=f' model edges {g.sum()} C4 {c4count(6,g,S)} known {bytes(np.packbits(g)) in set(map(bytes,np.packbits(K[kn],axis=1))) if kn else "-"}'
    s.delete(); print(msg,flush=True)
