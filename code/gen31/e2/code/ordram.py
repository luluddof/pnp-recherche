# sanity: ordered Ramsey R_ord(K_a, AP_b) via SAT (red=K_a forbidden, blue=AP_b forbidden)
import itertools, sys, time
from pysat.solvers import Solver
def AP(b):
    seq=[]; lo,hi=0,b-1
    while lo<=hi:
        seq.append(lo); 
        if lo!=hi: seq.append(hi)
        lo+=1; hi-=1
    return [(min(u,v),max(u,v)) for u,v in zip(seq,seq[1:])]
def solve(a,b,n,solver='cadical195',tl=None):
    var={}
    for i,j in itertools.combinations(range(n),2): var[(i,j)]=len(var)+1
    cls=[]
    for S in itertools.combinations(range(n),a):
        cls.append([-var[e] for e in itertools.combinations(S,2)])
    E=AP(b)
    for S in itertools.combinations(range(n),b):
        cls.append([var[(S[u],S[v])] for u,v in E])
    with Solver(name=solver,bootstrap_with=cls) as s:
        t=time.time(); r=s.solve(); return r,time.time()-t,len(cls)
a,b=int(sys.argv[1]),int(sys.argv[2])
for n in map(int,sys.argv[3:]):
    print(a,b,n,solve(a,b,n),flush=True)
