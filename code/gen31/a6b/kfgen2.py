# faster exponent LP for Lemma KF (part-order model), general P. X over all subsets up to complement.
import itertools, sys, time
from fractions import Fraction as Fr
from rmax import *
def best(P,R,grid,transversal=False):
    d=sum(len(J) for J in P); partof={j:i for i,J in enumerate(P) for j in J}; m=len(P)
    if transversal:
        Xs=[frozenset(c for c in choice) for choice in itertools.product(*[sorted(J) for J in P])]
        Xs=[X for X in Xs if min(P[0]) in X]
    else:
        Xs=[frozenset(j for j in range(d) if bits[j]) for bits in itertools.product([0,1],repeat=d) if bits[0]==0]
    Rb=[[sorted(K) for K in Q] for Q in R]
    # kill options per type: list of (target part, sorted source parts multiset as tuple of parts)
    kopts=[]
    for Q in R:
        o=set()
        for K in Q:
            for j in K:
                S=tuple(sorted(partof[i] for i in K if i!=j))
                if partof[j] in S: continue
                o.add((partof[j],S))
        kopts.append(list(o))
    orders=list(itertools.permutations(range(m)))
    bestv=(Fr(-9),None)
    for es in itertools.product(range(grid+1),repeat=m):
        e=[Fr(es[partof[j]],grid) for j in range(d)]
        # kill thresholds per order
        kts=[]
        for od in orders:
            st={p:i for i,p in enumerate(od)}
            kt=[]
            for o in kopts:
                b=Fr(-9)
                for (tp,S) in o:
                    if all(st[s]<st[tp] for s in S):
                        b=max(b,1-sum(Fr(es[s],grid) for s in S))
                kt.append(b)
            kts.append(kt)
        for X in Xs:
            tgt=sum(Fr(es[i],grid) for i,J in enumerate(P) if 0<len(J&X)<len(J))
            fl=[sum(min(sum(e[j] for j in K if j in X),sum(e[j] for j in K if j not in X)) for K in Q) for Q in Rb]
            for s in sorted(set(fl)):
                if tgt-s<=bestv[0]: continue
                for oi,kt in enumerate(kts):
                    v=tgt-s
                    for i in range(len(R)):
                        if fl[i]>s:
                            if kt[i]<v: v=kt[i]
                            if v<=bestv[0]: break
                    if v>bestv[0]: bestv=(v,(sorted(X),es,orders[oi],[fmt(R[i]) for i in range(len(R)) if fl[i]>s]))
    return bestv
if __name__=='__main__':
    P=parse(sys.argv[1]); d=sum(len(J) for J in P)
    t0=time.time(); R=rmax(P,d)
    print(sys.argv[1],'|R_max|=',len(R),flush=True)
    print(best(P,R,int(sys.argv[2]),len(sys.argv)>3),'%.0fs'%(time.time()-t0),flush=True)
