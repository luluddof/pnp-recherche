# Completeness check (own encoding): every C4-free G in Q_n with >=T edges has a facet with >= Fmin edges (averaging);
# WLOG (Aut(Q_n)) that facet is {x_{n-1}=0}, equal to a rep A of a Q_{n-1} orbit, and is a maximum facet (all 2n facets <= |A|).
# For each rep A: SAT( C4-free, facet = A, |G|>=T, all facets <=|A|, G not in KNOWN ) must be UNSAT.
# Optional: maximal=True adds "G maximal C4-free" (every non-edge closes a square with 3 edges of G).
import numpy as np, time, sys
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from pysat.solvers import Solver
from r6lib import *
def facet_edges(n,j,b):
    E=my_edges(n); return [k for k,(u,v) in enumerate(E) if (u^v)!=(1<<j) and ((u>>j)&1)==b]
def run(n,reps,known,T,exact=False,maximal=False,log=None,tlimit=None,q4=False):
    """reps: list of Q_{n-1} 0/1 vectors (my indexing); known: (K,N) packed bits of labelled Q_n graphs (my indexing)"""
    E=my_edges(n); N=len(E); S=my_squares(n)
    E1=my_edges(n-1)
    fix=[my_eid(n,u,v) for (u,v) in E1]   # facet x_{n-1}=0: same vertex labels
    F0=facet_edges(n,n-1,0); assert sorted(fix)==sorted(F0)
    Kx=np.unpackbits(known,axis=1)[:,:N]
    keyK=np.packbits(Kx[:,fix],axis=1)
    from collections import defaultdict
    idx=defaultdict(list)
    for i,k in enumerate(map(bytes,keyK)): idx[k].append(i)
    facets=[facet_edges(n,j,b) for j in range(n) for b in range(2)]
    sq_of=defaultdict(list)
    for s in S:
        for e in s: sq_of[int(e)].append(s)
    results=[]
    for ri,A in enumerate(reps):
        t=time.time(); a=int(A.sum())
        cls=[[-(int(e)+1) for e in s] for s in S]
        for i,e in enumerate(fix): cls.append([e+1] if A[i] else [-(e+1)])
        pool=IDPool(start_from=N+1)
        lits=[e+1 for e in range(N)]
        if exact: cls+=CardEnc.equals(lits,bound=T,vpool=pool,encoding=EncType.kmtotalizer).clauses
        else: cls+=CardEnc.atleast(lits,bound=T,vpool=pool,encoding=EncType.kmtotalizer).clauses
        for f in facets:
            cls+=CardEnc.atmost([e+1 for e in f],bound=a,vpool=pool,encoding=EncType.kmtotalizer).clauses
        if q4:
            # valid redundant constraints: every Q4 subcube has <=24 edges (f(4)=24, checked by q4brute.py)
            import itertools
            for fc in itertools.combinations(range(n),n-4):
                for vals in range(1<<len(fc)):
                    es=[e for e,(u,v) in enumerate(E) if all(((u>>fc[t])&1)==((vals>>t)&1) and ((v>>fc[t])&1)==((vals>>t)&1) for t in range(len(fc)))]
                    assert len(es)==32
                    cls+=CardEnc.atmost([e+1 for e in es],bound=24,vpool=pool,encoding=EncType.kmtotalizer).clauses
        if maximal:
            for e in range(N):
                # e in G or some square through e has its other 3 edges in G
                cl=[e+1]
                for s in sq_of[e]:
                    o=[int(f) for f in s if f!=e]; y=pool.id(('sq',e,tuple(o))); cl.append(y)
                    for f in o: cls.append([-y,f+1])
                cls.append(cl)
        kn=idx.get(bytes(np.packbits(A)),[])
        free=[e for e in range(N) if e not in set(fix)]
        for i in kn:
            g=Kx[i]; cls.append([(-(e+1) if g[e] else (e+1)) for e in free])
        s=Solver(name='cadical195',bootstrap_with=cls); r=s.solve()
        model=None
        if r:
            m=s.get_model(); model=np.array([1 if m[e]>0 else 0 for e in range(N)],dtype=np.uint8)
        s.delete()
        msg=f'rep {ri} |A|={a} blocked {len(kn)} -> {"SAT" if r else "UNSAT"} {round(time.time()-t,1)}s'
        if r: msg+=f' edges {model.sum()} C4 {c4count(n,model,S)}'
        print(msg,flush=True)
        if log: open(log,'a').write(msg+'\n')
        results.append((ri,r,model))
    return results
