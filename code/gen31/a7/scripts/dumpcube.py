import sys; sys.path.insert(0,'.')
from cubes import make, gen_cubes, cube_clauses
from pysat.formula import CNF
ci=int(sys.argv[1]); out=sys.argv[2]
cubes=gen_cubes(8); pool,E,base,B,e,p,nonp,s_=make(8,True)
cl=cube_clauses(cubes[ci],pool,E,B,e,p,s_)
CNF(from_clauses=base+cl).to_file(out); print('written',out,len(base+cl))
