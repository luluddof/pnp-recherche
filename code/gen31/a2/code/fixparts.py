# SAT with fixed interval parts that are blue cliques
import sys, itertools, time, json
from ram import build, show
from pysat.solvers import Solver
from check import valid
rk=sys.argv[1]; a=int(sys.argv[2]); b=int(sys.argv[3]); sizes=list(map(int,sys.argv[4].split(','))); solver=sys.argv[5] if len(sys.argv)>5 else 'cadical195'
n=sum(sizes); part=[]
for k,s in enumerate(sizes): part+=[k]*s
e=build(n,(rk,a),b)
for i,j in itertools.combinations(range(n),2):
    if part[i]==part[j]: e.cls.append([-e.X(i,j)])
t0=time.time()
with Solver(name=solver,bootstrap_with=e.cls) as s:
    r=s.solve(); print(rk,a,b,'n',n,'parts',sizes,r,'%.1fs'%(time.time()-t0),flush=True)
    if r:
        M=set(l for l in s.get_model() if l>0); col={k:(1 if v in M else 0) for k,v in e.x.items()}
        print(valid(col,n,(rk,a),b)); print(show(col,n))
        json.dump({'%d,%d'%k:v for k,v in col.items()},open('../wit_%s%d_AP%d_n%d.json'%(rk,a,b,n),'w'))
