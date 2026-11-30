# independent: set partitions via restricted growth strings; admissible = P not finer than Q; maximal ones.
import itertools
from fractions import Fraction as Fr
def partitions(d):
    def rec(i,rgs,m):
        if i==d: yield tuple(rgs); return
        for b in range(m+2):
            yield from rec(i+1,rgs+[b],max(m,b))
    for r in rec(1,[0],0):
        blocks={}
        for i,b in enumerate(r): blocks.setdefault(b,set()).add(i+1)
        yield frozenset(frozenset(B) for B in blocks.values())
def finer(A,B): # every block of A inside a block of B
    return all(any(a<=b for b in B) for a in A)
def rmax(P,d):
    adm=[Q for Q in partitions(d) if not finer(P,Q)]
    return [Q for Q in adm if not any(Q2!=Q and finer(Q,Q2) for Q2 in adm)], adm
def fmt(Q): return '|'.join(''.join(map(str,sorted(K))) for K in sorted(Q,key=min))
def fl(Q,X,e): return sum(min(sum(e[j] for j in K if j in X),sum(e[j] for j in K if j not in X)) for K in Q)
if __name__=='__main__':
    # ---- d=6, Theorem 3
    P=[frozenset({1,2}),frozenset({3,4}),frozenset({5,6})]
    R,adm=rmax(P,6); print('d=6 |adm|=',len(adm),'|Rmax|=',len(R))
    # every admissible below some max
    assert all(any(finer(Q,M) for M in R) for Q in adm)
    X={1,3,5}; e={j:1 for j in range(1,7)}; pair={1:0,2:0,3:1,4:1,5:2,6:2}
    big=[];small=[]
    for Q in R:
        f=fl(Q,X,e)
        (big if f>2 else small).append((fmt(Q),f))
    print('flat exps >2:',big); print('max flat among others:',max(f for _,f in small),len(small))
    # crossing: 2-block {i,j} from different pairs, one in X one not
    cross=[fmt(Q) for Q in R if any(len(K)==2 and len({pair[j] for j in K})==2 and len(K&X)==1 for K in Q)]
    print('crossing types:',cross)
    # kill check for big: some block K, target j, sources in strictly earlier pairs (order 12,34,56), cost p^{|S|}<=p
    for Q,_ in big:
        Qs=[frozenset(int(c) for c in b) for b in Q.split('|')]
        opts=[(fmt([K]),j,len(K)-1) for K in Qs for j in K if all(pair[i]<pair[j] for i in K if i!=j)]
        print('  ',Q,'kill opts (block,target,|S|):',opts)
    # also: are there admissible non-max types (all) with flat>2 lacking a cost-p kill? (sanity: monotone)
