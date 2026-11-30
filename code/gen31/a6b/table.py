import sys
from fractions import Fraction as Fr
from rmax import *
R=rmax(parse('12|34|56'),6)
es=[Fr(int(x),int(sys.argv[2])) for x in sys.argv[1].split(',')]
X=frozenset(int(c)-1 for c in sys.argv[3])
e=[es[0],es[0],es[1],es[1],es[2],es[2]]
tgt=sum(es[t] for t,(i,j) in enumerate([(0,1),(2,3),(4,5)]) if (i in X)!=(j in X))
print('target',tgt)
for Q in R:
    fl=sum(min(sum(e[j] for j in K&X),sum(e[j] for j in K-X)) for K in Q)
    print(fmt(Q),'flat',fl,'ratio',tgt-fl)
