# strategy search: restricted flattening + kills. exponents e (per pair), X bipartition.
# each type: flatten (exponent sum_K min(rowexp,colexp)) or kill via block K into coord j: threshold 1 - sum_{K\j} e  (sources = K\j)
import itertools, sys
from fractions import Fraction as Fr
from rmax import *
pairs=[(0,1),(2,3),(4,5)]
def best(R,grid=6,verbose=False):
    bestv=(Fr(-9),None)
    Xs=set()
    for bits in itertools.product([0,1],repeat=3):
        X=frozenset(p[b] for p,b in zip(pairs,bits)); Xs.add(X)
    for es in itertools.product(range(grid+1),repeat=3):
        e=[0]*6
        for (i,j),v in zip(pairs,es): e[i]=e[j]=Fr(v,grid)
        # kill options per type (ignore source/target conflicts: require target j not in any chosen source set -> approximate by requiring target pair exponent... keep simple: threshold 1-sum)
        killthr=[]
        for Q in R:
            best_k=Fr(-9)
            for K in Q:
                for j in K:
                    t=1-sum(e[i] for i in K if i!=j)
                    best_k=max(best_k,t)
            killthr.append(best_k)
        for X in Xs:
            tgt=sum(es[t] for t,(i,j) in enumerate(pairs) if (i in X)!=(j in X))/Fr(grid)
            fl=[sum(min(sum(e[j] for j in K&X),sum(e[j] for j in K-X)) for K in Q) for Q in R]
            # choose for each type kill or flatten: bound = min(min_killed thr, tgt - max_flat fl)
            # optimal: threshold s on flatten; kill those with fl > s
            cands=sorted(set(fl))
            for s in cands:
                kill=[i for i in range(len(R)) if fl[i]>s]
                v=min([tgt-s]+[killthr[i] for i in kill])
                if v>bestv[0]: bestv=(v,(sorted(X),es,[fmt(R[i]) for i in kill]))
    return bestv
if __name__=='__main__':
    if sys.argv[1]=='max':
        R=rmax(parse('12|34|56'),6)
    else: R=[parse(q) for q in sys.argv[1].split(',')]
    print(best(R,grid=int(sys.argv[2])))
