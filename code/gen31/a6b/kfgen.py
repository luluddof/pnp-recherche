# exponent LP for Lemma KF, general P (parts of size 2 or 3), part-order model:
# parts processed in an order; kill into coord j of part J with sources in strictly earlier parts: threshold 1 - sum_S e.
# flatten with X (any subset up to complement); target exponent = sum of e_J over parts split by X.
import itertools, sys
from fractions import Fraction as Fr
from rmax import *
def best(P,R,grid):
    d=sum(len(J) for J in P); partof={j:i for i,J in enumerate(P) for j in J}
    Xs=[frozenset(j for j in range(d) if bits[j]) for bits in itertools.product([0,1],repeat=d) if bits[0]==0]
    bestv=(Fr(-9),None)
    for es in itertools.product(range(grid+1),repeat=len(P)):
        e=[Fr(es[partof[j]],grid) for j in range(d)]
        fl={X:[sum(min(sum(e[j] for j in K&X),sum(e[j] for j in K-X)) for K in Q) for Q in R] for X in Xs}
        tg={X:sum(Fr(es[i],grid) for i,J in enumerate(P) if 0<len(J&X)<len(J)) for X in Xs}
        for order in itertools.permutations(range(len(P))):
            st={p:i for i,p in enumerate(order)}
            kt=[]
            for Q in R:
                b=Fr(-9)
                for K in Q:
                    for j in K:
                        S=[i for i in K if i!=j]
                        if all(st[partof[i]]<st[partof[j]] for i in S): b=max(b,1-sum(e[i] for i in S))
                kt.append(b)
            for X in Xs:
                f=fl[X]; t=tg[X]
                for s in set(f):
                    v=t-s
                    if v<=bestv[0]: continue
                    for i in range(len(R)):
                        if f[i]>s: v=min(v,kt[i])
                    if v>bestv[0]: bestv=(v,(sorted(X),es,order,[fmt(R[i]) for i in range(len(R)) if f[i]>s]))
    return bestv
if __name__=='__main__':
    P=parse(sys.argv[1]); d=sum(len(J) for J in P)
    R=rmax(P,d) if sys.argv[2]=='max' else [parse(q) for q in sys.argv[2].split(',')]
    print(sys.argv[1],len(R),best(P,R,int(sys.argv[3])),flush=True)
