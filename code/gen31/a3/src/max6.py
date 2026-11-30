# enumerate maximal (non-extendable) C4-free Q6 graphs with exactly T edges, via min-M-dim decomposition.
# args: T  reps-selection (e.g. 56 or 55)  [start end]
import sys,time,pickle,numpy as np
from qc import *; from canon_nb import *
from pysat.card import CardEnc,EncType
from pysat.formula import IDPool
from pysat.solvers import Solver
T=int(sys.argv[1]); kA=int(sys.argv[2]); r0=int(sys.argv[3]); r1=int(sys.argv[4]); outf=sys.argv[5]
n=6; h=32; E,idx,S=squares(n); N=len(E); Es,idxs=eindex(5); Ns=len(Es)
side0=[idx[(u,w)] for (u,w) in Es]; side1=[idx[(u+h,w+h)] for (u,w) in Es]
P6=np.load('../P6.npy'); Vs=vautos(5); Ps=vperm_to_eperm(5,Vs)
L=pickle.load(open('../q5.pkl','rb'))
reps=[np.unpackbits(np.frombuffer(c,dtype=np.uint8))[:Ns] for c,st in L[kA]]
def mat(j): return [k for k,(u,w) in enumerate(E) if (u^w)==(1<<j)]
sq_of=[[] for _ in range(N)]
for s in S:
    for e in s: sq_of[e].append(s)
fmax=T//n  # min-M dim has |M|<=floor(T/n)
found={}
for ri in range(r0,min(r1,len(reps))):
    x=reps[ri]; t=time.time(); nsol=0
    imgs=np.zeros_like(Ps,dtype=np.uint8); imgs[np.arange(Ps.shape[0])[:,None],Ps]=x[None,:]
    stab=np.nonzero(np.all(imgs==x[None,:],axis=1))[0]
    stabE=vperm_to_eperm(n,np.array([np.concatenate([Vs[s],Vs[s]+h]) for s in stab]))
    for m0 in range(0,fmax+1):
        eB=T-kA-m0
        if eB>kA or eB<0: continue
        if eB>56: continue
        pool=IDPool(start_from=N+1)
        cls=[[-(p+1),-(q+1),-(r+1),-(s+1)] for p,q,r,s in S]
        for i in range(Ns): cls.append([side0[i]+1] if x[i] else [-(side0[i]+1)])
        cls+=CardEnc.equals([e+1 for e in side1],bound=eB,vpool=pool,encoding=EncType.seqcounter).clauses
        cls+=CardEnc.equals([e+1 for e in mat(5)],bound=m0,vpool=pool,encoding=EncType.seqcounter).clauses
        for j in range(5):
            cls+=CardEnc.atleast([e+1 for e in mat(j)],bound=m0,vpool=pool,encoding=EncType.seqcounter).clauses
        # maximality: for each edge e: x_e or some square through e has its other 3 edges present
        for e in range(N):
            cl=[e+1]
            for s in sq_of[e]:
                a=pool.id(('sq',e,s)); cl.append(a)
                for f in s:
                    if f!=e: cls.append([-a,f+1])
            cls.append(cl)
        s=Solver(name='cadical195',bootstrap_with=cls)
        while s.solve():
            m=s.get_model(); y=np.array([1 if m[i]>0 else 0 for i in range(N)],dtype=np.uint8); nsol+=1
            ne,c4=check(n,[E[i] for i in range(N) if y[i]]); assert ne==T and c4==0,(ne,c4)
            b,st=canon_words(y,P6); found.setdefault(b.tobytes(),(T,st))
            im=np.zeros((stabE.shape[0],N),dtype=np.uint8); im[np.arange(stabE.shape[0])[:,None],stabE]=y[None,:]
            for row in np.unique(im,axis=0): s.add_clause([-(int(i)+1) if row[i] else int(i)+1 for i in range(N)])
        s.delete()
    print('rep',kA,ri,'|stab|',len(stab),'sols',nsol,'orbits',len(found),'t',round(time.time()-t,1),flush=True)
    pickle.dump(found,open(outf,'wb'))
print('done',len(found))
