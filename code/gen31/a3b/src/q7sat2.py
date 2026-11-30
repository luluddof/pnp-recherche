# For a fixed Q6 graph A (orbit rep): is there a C4-free Q6 graph B with Bmin<=|B|<=Bmax and an independent set I of A∩B
# with |B|+|I| >= K ?  (=> Q7 graph A ∪ B ∪ M with |A|+K edges).  Optional redundant constraints.
# args: listfile index K Bmin Bmax [dump-file]
import sys,time,pickle,numpy as np
from qc import *
from pysat.card import CardEnc,EncType
from pysat.formula import IDPool,CNF
from pysat.solvers import Solver
fn=sys.argv[1]; ai=int(sys.argv[2]); K=int(sys.argv[3]); Bmin=int(sys.argv[4]); Bmax=int(sys.argv[5]); dump=sys.argv[6] if len(sys.argv)>6 else None
n=6; E,idx,S=squares(n); N=len(E)
d=pickle.load(open(fn,'rb')); keys=list(d.keys())
w=np.frombuffer(keys[ai],dtype=np.uint64); x=np.array([(int(w[p>>6])>>(63-(p&63)))&1 for p in range(N)],dtype=np.uint8)
eA=int(x.sum())
B=lambda e:e+1; I=lambda v:N+1+v
pool=IDPool(start_from=N+64+1)
cls=[[-B(p),-B(q),-B(r),-B(s)] for p,q,r,s in S]
for e in range(N):
    if x[e]: u,v=E[e]; cls.append([-B(e),-I(u),-I(v)])
lits=[B(e) for e in range(N)]+[I(v) for v in range(64)]
cls+=CardEnc.atleast(lits,bound=K,vpool=pool,encoding=EncType.seqcounter).clauses
cls+=CardEnc.atmost([B(e) for e in range(N)],bound=Bmax,vpool=pool,encoding=EncType.seqcounter).clauses
cls+=CardEnc.atleast([B(e) for e in range(N)],bound=Bmin,vpool=pool,encoding=EncType.seqcounter).clauses
# redundant: subcube bounds f(5)=56, f(4)=24 (valid for any C4-free graph)
import itertools
for dims_free,bound in ((5,56),(4,24)):
    for fixed in itertools.combinations(range(n),n-dims_free):
        for vals in range(1<<len(fixed)):
            sub=[e for e,(u,v) in enumerate(E) if all(((u>>fixed[k])&1)==((vals>>k)&1) and ((v>>fixed[k])&1)==((vals>>k)&1) for k in range(len(fixed)))]
            cls+=CardEnc.atmost([B(e) for e in sub],bound=bound,vpool=pool,encoding=EncType.seqcounter).clauses
if dump: CNF(from_clauses=cls).to_file(dump); print('dumped',dump); sys.exit()
t=time.time(); s=Solver(name='cadical195',bootstrap_with=cls)
r=s.solve(); print('A',ai,'eA',eA,'K',K,'B in',Bmin,Bmax,'->',r,round(time.time()-t,1),flush=True)
if r:
    m=s.get_model(); y=[e for e in range(N) if m[e]>0]; Iv=[v for v in range(64) if m[N+v]>0]
    print('B',len(y),'I',len(Iv)); pickle.dump((x,y,Iv),open(f'../res/sat_{ai}_{K}.pkl','wb'))
