# Q_n = Q_{n-1} x K2 gluing search.  For each orbit rep A (side 0, top dim n-1):
#   find all (B,M) with Q_n graph C4-free, |M|<=Mmax, Bmin<=e(B)<=e(A), total>=T.
import sys,time,pickle,argparse,numpy as np
from qc import *
from pysat.card import CardEnc,EncType
from pysat.formula import IDPool
from pysat.solvers import Solver
ap=argparse.ArgumentParser()
ap.add_argument('n',type=int); ap.add_argument('alist'); ap.add_argument('--Amin',type=int,required=True)
ap.add_argument('--T',type=int,required=True); ap.add_argument('--Mmax',type=int,required=True)
ap.add_argument('--Bmin',type=int,default=0)
ap.add_argument('--fsub',type=int,default=None,help='bound for all Q_{n-1} facets')
ap.add_argument('--fsub2',type=int,default=None,help='bound for all Q_{n-2} subcubes')
ap.add_argument('--enum',action='store_true'); ap.add_argument('--out',default=None)
ap.add_argument('--pairmax',type=int,default=None,help='each opposite Q_{n-1} facet pair sum <= this')
ap.add_argument('--Bmax',type=int,default=None)
ap.add_argument('--only',type=str,default=None)
ap.add_argument('--solver',default='cadical195')
a=ap.parse_args()
n=a.n; h=1<<(n-1)
E,idx,S=squares(n); N=len(E)
Es,idxs=eindex(n-1); Ns=len(Es)
side0=[idx[(u,w)] for (u,w) in Es]; side1=[idx[(u+h,w+h)] for (u,w) in Es]; Mv=[idx[(v,v+h)] for v in range(h)]
alist=pickle.load(open(a.alist,'rb'))
reps=[]
for k in sorted(alist,reverse=True):
    if k<a.Amin: continue
    for c,st in alist[k]:
        x=np.unpackbits(np.frombuffer(c,dtype=np.uint8))[:Ns]; assert x.sum()==k; reps.append((k,x))
print('reps',len(reps),flush=True)
def subcube_edges(dims_free,fixed):
    # edges of the subcube where coords not in dims_free fixed to bits of 'fixed'
    out=[]
    for k,(u,w) in enumerate(E):
        d=(u^w).bit_length()-1
        if d not in dims_free: continue
        ok=all(((u>>j)&1)==((fixed>>j)&1) for j in range(n) if j not in dims_free)
        if ok: out.append(k)
    return out
extra=[]
if a.fsub is not None:
    for j in range(n-1):
        for b in (0,1):
            extra.append((subcube_edges([i for i in range(n) if i!=j],b<<j),a.fsub))
pairs_extra=[]
if a.pairmax is not None:
    for j in range(n):
        f0=subcube_edges([i for i in range(n) if i!=j],0); f1=subcube_edges([i for i in range(n) if i!=j],1<<j)
        extra.append((f0+f1,a.pairmax))
if a.fsub2 is not None:
    for j1 in range(n):
        for j2 in range(j1+1,n):
            for b in range(4):
                fx=((b&1)<<j1)|((b>>1)<<j2)
                extra.append((subcube_edges([i for i in range(n) if i not in (j1,j2)],fx),a.fsub2))
Vs=vautos(n-1); Ps=vperm_to_eperm(n-1,Vs)
if a.enum:
    Vn=vautos(n); Pn=vperm_to_eperm(n,Vn)
found={}
tot0=time.time()
for ri,(kA,x) in enumerate(reps):
    if a.only is not None and str(ri) not in a.only.split(','): continue
    t=time.time()
    pool=IDPool(start_from=N+1)
    cls=[[-(p+1),-(q+1),-(r+1),-(s+1)] for p,q,r,s in S]
    for i in range(Ns): cls.append([side0[i]+1] if x[i] else [-(side0[i]+1)])
    Bl=[e+1 for e in side1]; Ml=[e+1 for e in Mv]
    cls+=CardEnc.atmost(Ml,bound=a.Mmax,vpool=pool,encoding=EncType.seqcounter).clauses
    cls+=CardEnc.atmost(Bl,bound=kA if a.Bmax is None else min(kA,a.Bmax),vpool=pool,encoding=EncType.seqcounter).clauses
    if a.Bmin>0: cls+=CardEnc.atleast(Bl,bound=a.Bmin,vpool=pool,encoding=EncType.seqcounter).clauses
    cls+=CardEnc.atleast(Bl+Ml,bound=a.T-kA,vpool=pool,encoding=EncType.seqcounter).clauses
    for es,bd in extra:
        cls+=CardEnc.atmost([e+1 for e in es],bound=bd,vpool=pool,encoding=EncType.seqcounter).clauses
    # stabilizer of A acting on Q_n (fix top bit)
    imgs=np.zeros_like(Ps,dtype=np.uint8); imgs[np.arange(Ps.shape[0])[:,None],Ps]=x[None,:]
    stab=np.nonzero(np.all(imgs==x[None,:],axis=1))[0]
    stabV=[np.concatenate([Vs[s],Vs[s]+h]) for s in stab]
    stabE=vperm_to_eperm(n,np.array(stabV))
    s=Solver(name=a.solver,bootstrap_with=cls)
    nsol=0
    while s.solve():
        m=s.get_model(); y=np.array([1 if m[i]>0 else 0 for i in range(N)],dtype=np.uint8)
        nsol+=1
        assert check(n,[E[i] for i in range(N) if y[i]])[1]==0
        if not a.enum:
            print('SAT rep',ri,'total',int(y.sum()),flush=True); found[ri]=y; break
        c,st,_=canon(Pn,y)
        found.setdefault(c,(int(y.sum()),st))
        im=np.zeros((stabE.shape[0],N),dtype=np.uint8); im[np.arange(stabE.shape[0])[:,None],stabE]=y[None,:]
        for row in np.unique(im,axis=0):
            s.add_clause([-(int(i)+1) if row[i] else int(i)+1 for i in range(N)])
    s.delete()
    print('rep',ri,'eA',kA,'|stab|',len(stab),'sols',nsol,'canon_total',len(found),'t',round(time.time()-t,2),'T',round(time.time()-tot0,1),flush=True)
if a.out: pickle.dump(found,open(a.out,'wb'))
print('done',len(found))
