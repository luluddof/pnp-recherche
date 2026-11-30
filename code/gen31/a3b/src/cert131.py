# Re-run of A3's bad131.py enumeration (identical encoding), but dump the FINAL formula
# (base clauses + all blocking clauses added during enumeration) for external DRAT certification,
# and save the canonical keys of solutions found per rep.
import sys,time,pickle,numpy as np
from qc import *; from canon_nb import *
from pysat.card import CardEnc,EncType
from pysat.formula import IDPool,CNF
from pysat.solvers import Solver
T=131; n=6; h=32; E,idx,S=squares(n); N=len(E); Es,idxs=eindex(5); Ns=len(Es)
side0=[idx[(u,w)] for (u,w) in Es]; side1=[idx[(u+h,w+h)] for (u,w) in Es]
P6=np.load('../P6.npy'); Vs=vautos(5); Ps=vperm_to_eperm(5,Vs)
L=pickle.load(open('../q5.pkl','rb'))
reps=[np.unpackbits(np.frombuffer(c,dtype=np.uint8))[:Ns] for c,st in L[56]]
def facet(j,b): return [k for k,(u,w) in enumerate(E) if (u^w)!=(1<<j) and ((u>>j)&1)==b]
def mat(j): return [k for k,(u,w) in enumerate(E) if (u^w)==(1<<j)]
sq_of=[[] for _ in range(N)]
for s in S:
    for e in s: sq_of[e].append(s)
for ri in [int(a) for a in sys.argv[1].split(',')]:
    x=reps[ri]; t=time.time()
    pool=IDPool(start_from=N+1)
    cls=[[-(p+1),-(q+1),-(r+1),-(s+1)] for p,q,r,s in S]
    for i in range(Ns): cls.append([side0[i]+1] if x[i] else [-(side0[i]+1)])
    cls+=CardEnc.equals([e+1 for e in side1],bound=54,vpool=pool,encoding=EncType.seqcounter).clauses
    cls+=CardEnc.equals([e+1 for e in mat(5)],bound=21,vpool=pool,encoding=EncType.seqcounter).clauses
    for j in range(5):
        cls+=CardEnc.atleast([e+1 for e in mat(j)],bound=21,vpool=pool,encoding=EncType.seqcounter).clauses
        sel=pool.id(('sel',j))
        cls+=[c+[-sel] for c in CardEnc.atmost([e+1 for e in facet(j,0)],bound=54,vpool=pool,encoding=EncType.seqcounter).clauses]
        cls+=[c+[sel] for c in CardEnc.atmost([e+1 for e in facet(j,1)],bound=54,vpool=pool,encoding=EncType.seqcounter).clauses]
    for e in range(N):
        cl=[e+1]
        for s in sq_of[e]:
            a=pool.id(('sq',e,s)); cl.append(a)
            for f in s:
                if f!=e: cls.append([-a,f+1])
        cls.append(cl)
    CNF(from_clauses=cls).to_file(f'../cnf/bad131_rep{ri}_base.cnf')
    imgs=np.zeros_like(Ps,dtype=np.uint8); imgs[np.arange(Ps.shape[0])[:,None],Ps]=x[None,:]
    stab=np.nonzero(np.all(imgs==x[None,:],axis=1))[0]
    stabE=vperm_to_eperm(n,np.array([np.concatenate([Vs[s],Vs[s]+h]) for s in stab]))
    s=Solver(name='cadical195',bootstrap_with=cls); nsol=0; blocks=[]; keys={}
    while s.solve():
        m=s.get_model(); y=np.array([1 if m[i]>0 else 0 for i in range(N)],dtype=np.uint8); nsol+=1
        ne,c4=check(n,[E[i] for i in range(N) if y[i]]); assert ne==T and c4==0,(ne,c4)
        b,st=canon_words(y,P6); keys.setdefault(b.tobytes(),(T,st))
        im=np.zeros((stabE.shape[0],N),dtype=np.uint8); im[np.arange(stabE.shape[0])[:,None],stabE]=y[None,:]
        for row in np.unique(im,axis=0):
            c=[-(int(i)+1) if row[i] else int(i)+1 for i in range(N)]; s.add_clause(c); blocks.append(c)
    s.delete()
    CNF(from_clauses=cls+blocks).to_file(f'../cnf/bad131_rep{ri}_final.cnf')
    pickle.dump(keys,open(f'../res/bad131_rep{ri}_keys.pkl','wb'))
    print('rep',ri,'|stab|',len(stab),'sols',nsol,'blocks',len(blocks),'orbits',len(keys),'t',round(time.time()-t,1),flush=True)
