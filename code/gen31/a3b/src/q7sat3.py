# Q7 case m_min=43 (all 7 direction counts m_j>=43, sum 305), direction 7 split (A,B,M) with |A|=eA fixed (orbit rep),
# |B|=305-43-eA, |M|=43, M independent in A∩B, B C4-free.  Implied constraints (all valid in this case):
#   b_k >= 43 - a_k for k<6 ; every Q7 facet {x_k=c} (k<6) has A_kc+B_kc+|M∩{x_k=c}| <= 132 ; B subcube bounds f5=56,f4=24.
# args: listfile index [dump-file]
import sys,time,pickle,itertools,numpy as np
from qc import *
from pysat.card import CardEnc,EncType
from pysat.formula import IDPool,CNF
from pysat.solvers import Solver
fn=sys.argv[1]; ai=int(sys.argv[2]); dump=sys.argv[3] if len(sys.argv)>3 else None
n=6; E,idx,S=squares(n); N=len(E)
d=pickle.load(open(fn,'rb')); keys=list(d.keys())
w=np.frombuffer(keys[ai],dtype=np.uint64); x=np.array([(int(w[p>>6])>>(63-(p&63)))&1 for p in range(N)],dtype=np.uint8)
eA=int(x.sum()); eB=305-43-eA
dirs=[(u^v).bit_length()-1 for u,v in E]
a=[sum(1 for e in range(N) if x[e] and dirs[e]==k) for k in range(n)]
B=lambda e:e+1; I=lambda v:N+1+v
pool=IDPool(start_from=N+64+1); enc=EncType.seqcounter
cls=[[-B(p),-B(q),-B(r),-B(s)] for p,q,r,s in S]
for e in range(N):
    if x[e]: u,v=E[e]; cls.append([-B(e),-I(u),-I(v)])
cls+=CardEnc.equals([I(v) for v in range(64)],bound=43,vpool=pool,encoding=enc).clauses
cls+=CardEnc.equals([B(e) for e in range(N)],bound=eB,vpool=pool,encoding=enc).clauses
for k in range(n):
    cls+=CardEnc.atleast([B(e) for e in range(N) if dirs[e]==k],bound=43-a[k],vpool=pool,encoding=enc).clauses
    for c in range(2):
        fe=[e for e,(u,v) in enumerate(E) if dirs[e]!=k and ((u>>k)&1)==c]
        Ak=sum(int(x[e]) for e in fe)
        lits=[B(e) for e in fe]+[I(v) for v in range(64) if ((v>>k)&1)==c]
        cls+=CardEnc.atmost(lits,bound=132-Ak,vpool=pool,encoding=enc).clauses
for dims_free,bound in ((5,56),(4,24)):
    for fixed in itertools.combinations(range(n),n-dims_free):
        for vals in range(1<<len(fixed)):
            sub=[e for e,(u,v) in enumerate(E) if all(((u>>fixed[k])&1)==((vals>>k)&1) and ((v>>fixed[k])&1)==((vals>>k)&1) for k in range(len(fixed)))]
            cls+=CardEnc.atmost([B(e) for e in sub],bound=bound,vpool=pool,encoding=enc).clauses
if dump: CNF(from_clauses=cls).to_file(dump); print('dumped',dump,len(cls)); sys.exit()
t=time.time(); s=Solver(name='cadical195',bootstrap_with=cls)
r=s.solve(); print('A',ai,'eA',eA,'a',a,'->',r,round(time.time()-t,1),flush=True)
if r:
    m=s.get_model(); y=[e for e in range(N) if m[e]>0]; Iv=[v for v in range(64) if m[N+v]>0]
    print('B',len(y),'I',len(Iv)); pickle.dump((x,y,Iv),open(f'../res/sat3_{eA}_{ai}.pkl','wb'))
