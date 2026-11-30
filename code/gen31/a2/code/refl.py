# reflective version: forbid blue AP_b and blue reversed AP_b, red MC_a
import sys, math
from ram import Enc, add_blue_AP, add_red_MC
from pysat.solvers import Solver
a=int(sys.argv[1]); b=int(sys.argv[2]); n=int(sys.argv[3])
e=Enc(n); add_red_MC(e,a); add_blue_AP(e,b)
# reversed: map vertex i -> n-1-i ; build a second encoder sharing colour vars
e2=Enc(n); e2.nv=e.nv
e2.x={(i,j):e.x[(n-1-j,n-1-i)] for (i,j) in e.x}
add_blue_AP(e2,b)
with Solver(name='cadical195',bootstrap_with=e.cls+e2.cls) as s:
    print('MC%d AP%d+APr%d n=%d'%(a,b,b,n), s.solve(), 'floor value',math.floor((a-0.5)*(b-1)),'ceil',math.ceil((a-0.5)*(b-1)))
