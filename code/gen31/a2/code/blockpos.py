# does an extremal colouring exist containing a blue (b-1)-clique interval block [p,p+b-2] red to all other vertices?
import sys, itertools
from ram import build
from pysat.solvers import Solver
rk=sys.argv[1]; a=int(sys.argv[2]); b=int(sys.argv[3]); n=int(sys.argv[4])
res=[]
for p in range(n-(b-1)+1):
    e=build(n,(rk,a),b)
    B=set(range(p,p+b-1))
    for i,j in itertools.combinations(range(n),2):
        if i in B and j in B: e.cls.append([-e.X(i,j)])
        elif i in B or j in B: e.cls.append([e.X(i,j)])
    with Solver(name='cadical195',bootstrap_with=e.cls) as s:
        res.append((p,s.solve()))
print(rk,a,b,n,res)
