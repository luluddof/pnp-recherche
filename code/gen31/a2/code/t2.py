import sys, math; from ram import *; from check import valid
from pysat.solvers import Solver
import threading
rk=sys.argv[1]; a=int(sys.argv[2]); bs=list(map(int,sys.argv[3].split(','))); tl=float(sys.argv[4])
def conj(rk,a,b):
    if rk=='MC': return math.ceil((2*a-1)*(b-1)/2)
    return math.ceil((3*a*b-5*a)/2)-2*b+5
for b in bs:
    c=conj(rk,a,b)
    for n in (c-1,c):
        e=build(n,(rk,a),b)
        s=Solver(name='cadical195',bootstrap_with=e.cls)
        tm=threading.Timer(tl,lambda: s.interrupt()); tm.start()
        t=time.time(); r=s.solve_limited(expect_interrupt=True); dt=time.time()-t; tm.cancel()
        extra=''
        if r:
            M=set(l for l in s.get_model() if l>0); col={k:(1 if v in M else 0) for k,v in e.x.items()}
            extra=valid(col,n,(rk,a),b)
        print(rk,a,b,'conj',c,'n',n,r,round(dt,1),extra,flush=True)
        s.delete()
