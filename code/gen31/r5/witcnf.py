# encoding completeness check: the 19-vertex construction must satisfy the n=19 CNF (solver with x fixed)
from enc import encode
from chk import ord_word, word_colouring
from pysat.solvers import Solver
w,m=ord_word(3,9); n=len(w); bl,rd=word_colouring(w,m)
nv,cls,X=encode(n,3,9)
ass=[(v if bl(i,j) else -v) for (i,j),v in X.items()]
with Solver(name='cadical195',bootstrap_with=cls) as s: print('n',n,'witness consistent with CNF:',s.solve(assumptions=ass))
