# strategy search: restricted flattening + ordered kills (see notes). exponents e per pair, X bipartition, order of coords.
import itertools, sys
from fractions import Fraction as Fr
from rmax import *
pairs=[(0,1),(2,3),(4,5)]; partner={0:1,1:0,2:3,3:2,4:5,5:4}
def best(R,grid=6):
    bestv=(Fr(-9),None)
    Xs=[frozenset(p[b] for p,b in zip(pairs,bits)) for bits in itertools.product([0,1],repeat=3)]
    orders=[sum(([p[0],p[1]] if b==0 else [p[1],p[0]] for p,b in zip(po,bs)),[]) for po in itertools.permutations(pairs) for bs in itertools.product([0,1],repeat=3)]
    for es in itertools.product(range(grid+1),repeat=3):
        e=[0]*6
        for (i,j),v in zip(pairs,es): e[i]=e[j]=Fr(v,grid)
        fls={X:[sum(min(sum(e[j] for j in K&X),sum(e[j] for j in K-X)) for K in Q) for Q in R] for X in Xs}
        tg={X:sum(es[t] for t,(i,j) in enumerate(pairs) if (i in X)!=(j in X))/Fr(grid) for X in Xs}
        for od in orders:
            pos={c:i for i,c in enumerate(od)}
            killthr=[]
            for Q in R:
                bk=Fr(-9)
                for K in Q:
                    for j in K:
                        if all(pos[i]<pos[j] for i in K if i!=j):
                            base=1 if pos[partner[j]]>pos[j] else e[j]
                            bk=max(bk,base-sum(e[i] for i in K if i!=j))
                killthr.append(bk)
            for X in Xs:
                fl=fls[X]; tgt=tg[X]
                for s in set(fl):
                    v=tgt-s
                    if v<=bestv[0]: continue
                    for i in range(len(R)):
                        if fl[i]>s: v=min(v,killthr[i])
                    if v>bestv[0]: bestv=(v,(sorted(X),es,od,[fmt(R[i]) for i in range(len(R)) if fl[i]>s]))
    return bestv
if __name__=='__main__':
    R=rmax(parse('12|34|56'),6) if sys.argv[1]=='max' else [parse(q) for q in sys.argv[1].split(',')]
    print(best(R,grid=int(sys.argv[2])))
