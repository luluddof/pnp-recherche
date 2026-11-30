# best exponent of restricted-flattening bound for P=12|34|56 and family R
import itertools, sys
from fractions import Fraction as Fr
def parse(s): return [frozenset(int(c)-1 for c in b) for b in s.split('|')]
pairs=[(0,1),(2,3),(4,5)]
def best(R,grid=12):
    bestv=(-9,None)
    for X in itertools.product([0,1],repeat=6):
        X=frozenset(j for j in range(6) if X[j])
        for es in itertools.product(range(grid+1),repeat=3):
            e=[0]*6
            for (i,j),v in zip(pairs,es): e[i]=e[j]=Fr(v,grid)
            tgt=sum(es[t] for t,(i,j) in enumerate(pairs) if (i in X)!=(j in X))/Fr(grid)
            mx=max(sum(min(sum(e[j] for j in K&X),sum(e[j] for j in K-X)) for K in Q) for Q in R)
            v=tgt-mx
            if v>bestv[0]: bestv=(v,(sorted(X),es))
    return bestv
if __name__=='__main__':
    R=[parse(q) for q in sys.argv[1].split(',')]
    print(best(R))
