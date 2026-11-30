# SAT: vertices split into <=P interval parts with no red edge inside a part (parts = blue cliques); classes optional
import sys, itertools
from ram import build, show
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
from check import valid
rk=sys.argv[1]; a=int(sys.argv[2]); b=int(sys.argv[3]); n=int(sys.argv[4]); P=int(sys.argv[5])
e=build(n,(rk,a),b)
beta=[e.new() for v in range(n-1)]
for i,j in itertools.combinations(range(n),2):
    e.cls.append([-e.X(i,j)]+[beta[v] for v in range(i,j)])
card=CardEnc.atmost(lits=beta,bound=P-1,top_id=e.nv,encoding=EncType.seqcounter)
with Solver(name='cadical195',bootstrap_with=e.cls+card.clauses) as s:
    r=s.solve(); print(rk,a,b,n,'parts<=',P,r,flush=True)
    if r:
        M=set(l for l in s.get_model() if l>0); col={k:(1 if v in M else 0) for k,v in e.x.items()}
        print(valid(col,n,(rk,a),b)); print('boundaries after',[v for v in range(n-1) if beta[v] in M]); print(show(col,n))
