# solve DIMACS with pysat cadical195, dump binary DRAT proof (raw, unstripped) to file
import sys, time
from pysat.formula import CNF
from pysat.solvers import Solver
import pysolvers
fn, prf = sys.argv[1], sys.argv[2]
cnf = CNF(from_file=fn)
t = time.time()
s = Solver(name='cadical195', with_proof=True, bootstrap_with=cnf.clauses)
r = s.solve()
dt = time.time() - t
print(fn, 'SAT' if r else 'UNSAT', '%.1fs' % dt, flush=True)
if r:
    m = s.get_model()
    with open(fn + '.model', 'w') as f: f.write(' '.join(map(str, m)) + '\n')
else:
    import shutil
    pysolvers.flushpr(s.solver.prfp); s.solver.prfile.seek(0)
    with open(prf, 'wb') as f: shutil.copyfileobj(s.solver.prfile, f)
    print('proof written', prf, flush=True)
