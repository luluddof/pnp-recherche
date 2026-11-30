# fallback: split on edge colours (all 2^k sign patterns = exhaustive cover), write one CNF per cube (units appended)
import sys, itertools
from enc import encode, write_dimacs
n,a,b=map(int,sys.argv[1:4]); edges=[tuple(map(int,e.split('-'))) for e in sys.argv[4:]]
nv,cls,X=encode(n,a,b)
for signs in itertools.product([1,-1],repeat=len(edges)):
    units=[[s*X[e]] for s,e in zip(signs,edges)]
    tag=''.join('b' if s>0 else 'r' for s in signs)
    write_dimacs('K%d_AP%d_n%d_%s.cnf'%(a,b,n,tag),nv,cls+units); print(tag)
