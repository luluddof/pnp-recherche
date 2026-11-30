import sys,time
from qc import *
from pysat.card import CardEnc,EncType
from pysat.formula import IDPool
from pysat.solvers import Solver
n=int(sys.argv[1]); k=int(sys.argv[2]); sv=sys.argv[3]; enc=getattr(EncType,sys.argv[4])
E,idx,S=squares(n); N=len(E)
pool=IDPool(start_from=N+1)
cls=[[-(a+1),-(b+1),-(c+1),-(d+1)] for a,b,c,d in S]
cls+=CardEnc.atleast(list(range(1,N+1)),bound=k,vpool=pool,encoding=enc).clauses
t=time.time()
with Solver(name=sv,bootstrap_with=cls) as s:
    r=s.solve(); print(n,k,sv,r,round(time.time()-t,2),flush=True)
    if r:
        m=s.get_model(); print(check(n,[E[i] for i in range(N) if m[i]>0]))
