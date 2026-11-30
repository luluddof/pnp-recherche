# independent naive encoding (all b-subsets) for K_a vs AP_b, as a cross-check of UNSAT claims
import itertools, sys, time
from pysat.solvers import Solver
from check import AP_edges
a,b,n=map(int,sys.argv[1:4]); solver=sys.argv[4] if len(sys.argv)>4 else 'kissat404'
var={}
for i,j in itertools.combinations(range(n),2): var[(i,j)]=len(var)+1
cls=[[-var[e] for e in itertools.combinations(S,2)] for S in itertools.combinations(range(n),a)]
E=AP_edges(b)
for S in itertools.combinations(range(n),b): cls.append([var[(S[u],S[v])] for u,v in E])
t=time.time()
with Solver(name=solver,bootstrap_with=cls) as s:
    print('naive K%d AP%d n=%d %s'%(a,b,n,solver), s.solve(), '%.1fs'%(time.time()-t), 'clauses',len(cls), flush=True)
