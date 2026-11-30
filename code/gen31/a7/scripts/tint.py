import sys,time
from threading import Timer
from pysat.formula import CNF
from pysat.solvers import Solver
cnf=CNF(from_file='t6_none.cnf')
for name in ['glucose42','maplechrono']:
    try:
        with Solver(name=name,bootstrap_with=cnf.clauses) as s:
            t=time.time(); tm=Timer(3,lambda: s.interrupt()); tm.start()
            r=s.solve_limited(expect_interrupt=True); tm.cancel()
            print(name,r,round(time.time()-t,1),flush=True)
    except Exception as ex: print(name,'ERR',ex)
