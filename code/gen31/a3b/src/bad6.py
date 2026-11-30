# Q6 bad case: every dim j: facets {x_j=0,x_j=1} have edge counts {56,54} (not 55,55), |M_j|=22, total 132.
# A = facet x5=0 fixed to a 56-rep. enumerate all solutions up to Stab(A); canonicalize under Aut(Q6).
import sys,time,pickle,numpy as np
from qc import *; from canon_nb import *
from pysat.card import CardEnc,EncType,ITotalizer
from pysat.formula import IDPool
from pysat.solvers import Solver
TEST=len(sys.argv)>1 and sys.argv[1]=='test'
DUMP=len(sys.argv)>1 and sys.argv[1]=='dump'
only=None
n=6; h=32; E,idx,S=squares(n); N=len(E); Es,idxs=eindex(5); Ns=len(Es)
side0=[idx[(u,w)] for (u,w) in Es]; side1=[idx[(u+h,w+h)] for (u,w) in Es]
P6=np.load('../P6.npy'); Vs=vautos(5); Ps=vperm_to_eperm(5,Vs)
L=pickle.load(open('../q5.pkl','rb'))
reps=[np.unpackbits(np.frombuffer(c,dtype=np.uint8))[:Ns] for c,st in L[56]]
def facet(j,b): return [k for k,(u,w) in enumerate(E) if (u^w)!=(1<<j) and ((u>>j)&1)==b]
def mat(j): return [k for k,(u,w) in enumerate(E) if (u^w)==(1<<j)]
found={}
for ri,x in enumerate(reps):
    if only is not None and ri not in only: continue
    t=time.time()
    top=N+1
    cls=[[-(p+1),-(q+1),-(r+1),-(s+1)] for p,q,r,s in S]
    for i in range(Ns): cls.append([side0[i]+1] if x[i] else [-(side0[i]+1)])
    for j in range(n):
        lits0=[k+1 for k in facet(j,0)]; lits1=[k+1 for k in facet(j,1)]
        if TEST and j<5:
            pool=IDPool(start_from=top+1)
            cls+=CardEnc.equals(lits0+lits1,bound=110,vpool=pool,encoding=EncType.seqcounter).clauses
            cls+=CardEnc.atmost(lits0,bound=56,vpool=pool,encoding=EncType.seqcounter).clauses
            cls+=CardEnc.atmost(lits1,bound=56,vpool=pool,encoding=EncType.seqcounter).clauses
            cls+=CardEnc.equals([k+1 for k in mat(j)],bound=22,vpool=pool,encoding=EncType.seqcounter).clauses
            top=pool.top+1
            continue
        sel=top+1; top+=1
        pool=IDPool(start_from=top+1)
        def cond(cl,lit): return [c+[lit] for c in cl]
        cls+=cond(CardEnc.atleast(lits0,bound=56,vpool=pool,encoding=EncType.seqcounter).clauses,-sel)
        cls+=cond(CardEnc.atmost(lits1,bound=54,vpool=pool,encoding=EncType.seqcounter).clauses,-sel)
        cls+=cond(CardEnc.atmost(lits0,bound=54,vpool=pool,encoding=EncType.seqcounter).clauses,sel)
        cls+=cond(CardEnc.atleast(lits1,bound=56,vpool=pool,encoding=EncType.seqcounter).clauses,sel)
        cls+=CardEnc.atmost(lits0,bound=56,vpool=pool,encoding=EncType.seqcounter).clauses
        cls+=CardEnc.atmost(lits1,bound=56,vpool=pool,encoding=EncType.seqcounter).clauses
        cls+=CardEnc.equals([k+1 for k in mat(j)],bound=22,vpool=pool,encoding=EncType.seqcounter).clauses
        top=pool.top+1
    imgs=np.zeros_like(Ps,dtype=np.uint8); imgs[np.arange(Ps.shape[0])[:,None],Ps]=x[None,:]
    stab=np.nonzero(np.all(imgs==x[None,:],axis=1))[0]
    stabE=vperm_to_eperm(n,np.array([np.concatenate([Vs[s],Vs[s]+h]) for s in stab]))
    if DUMP:
        from pysat.formula import CNF
        CNF(from_clauses=cls).to_file(f'../cnf/bad6_rep{ri}.cnf'); continue
    s=Solver(name='cadical195',bootstrap_with=cls); nsol=0
    while s.solve():
        m=s.get_model(); y=np.array([1 if m[i]>0 else 0 for i in range(N)],dtype=np.uint8); nsol+=1
        ne,c4=check(n,[E[i] for i in range(N) if y[i]]); assert ne==132 and c4==0,(ne,c4)
        b,st=canon_words(y,P6); found.setdefault(b.tobytes(),(132,st))
        im=np.zeros((stabE.shape[0],N),dtype=np.uint8); im[np.arange(stabE.shape[0])[:,None],stabE]=y[None,:]
        for row in np.unique(im,axis=0): s.add_clause([-(int(i)+1) if row[i] else int(i)+1 for i in range(N)])
        print(' sol',nsol,round(time.time()-t,1),flush=True)
    s.delete()
    print('rep',ri,'|stab|',len(stab),'sols',nsol,'orbits',len(found),'t',round(time.time()-t,1),flush=True)
    pickle.dump(found,open('../q6orb132_bad.pkl' if not TEST else '../q6orb132_badtest.pkl','wb'))
print('done',len(found))
