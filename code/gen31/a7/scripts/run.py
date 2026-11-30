import sys,time
from pysat.formula import CNF
from pysat.solvers import Solver
f,name,out=sys.argv[1],sys.argv[2],sys.argv[3]
cnf=CNF(from_file=f); t=time.time()
with Solver(name=name,bootstrap_with=cnf.clauses) as s:
    r=s.solve(); print(f,name,'result',r,'time %.1f'%(time.time()-t),flush=True)
    if r: open(out,'w').write(' '.join(map(str,s.get_model()))+'\n')
