import sys, time, json
from ram import build, show
from check import valid
from pysat.solvers import Solver
rk=sys.argv[1]; a=int(sys.argv[2]); b=int(sys.argv[3]); n=int(sys.argv[4]); solver=sys.argv[5] if len(sys.argv)>5 else 'cadical195'
e=build(n,(rk,a),b)
t=time.time()
with Solver(name=solver,bootstrap_with=e.cls) as s:
    r=s.solve(); print(rk,a,b,n,solver,r,'%.1fs'%(time.time()-t),flush=True)
    if r:
        M=set(l for l in s.get_model() if l>0); col={k:(1 if v in M else 0) for k,v in e.x.items()}
        print(valid(col,n,(rk,a),b)); print(show(col,n))
        json.dump({'%d,%d'%k:v for k,v in col.items()},open('../wit_%s%d_AP%d_n%d.json'%(rk,a,b,n),'w'))
