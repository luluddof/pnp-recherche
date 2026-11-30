# Independent re-implementation (G31-R1) of the move search: base, T1, T3' (+ optional T6, T7).
# Partitions are frozensets of frozensets of ints. No canonicalisation (exact keys), all P enumerated.
import sys, itertools
from functools import lru_cache
sys.setrecursionlimit(100000)
def setparts(lst):
    if not lst: yield []; return
    a=lst[0]
    for p in setparts(lst[1:]):
        yield [frozenset([a])]+p
        for i in range(len(p)):
            yield p[:i]+[p[i]|{a}]+p[i+1:]
def F(p): return frozenset(map(frozenset,p))
def leq(P,Q): # P finer than or equal Q
    return all(any(J<=K for K in Q) for J in P)
def rest(Q,S): return F([K-S for K in Q if K-S])
def maxi(R): return frozenset(Q for Q in R if not any(Q2!=Q and leq(Q,Q2) for Q2 in R))
T6ON=False; T7ON=False
@lru_cache(maxsize=None)
def ok(G,P,R):
    # True if Phi(P,R) derivable. Cycle-free since every move strictly reduces (|G|, |R|) lexicographically
    R=maxi(R)
    assert R and not any(leq(P,Q) for Q in R)
    if len(P)==1: return True
    sing={min(J) for J in P if len(J)==1}
    for Q in R:
        if any(len(K)==1 and min(K) not in sing for K in Q):
            R2=R-{Q}
            if not R2 or ok(G,P,R2): return True
    if T7ON and all(len(J)==2 for J in P):
        pr=[sorted(J) for J in P]; s=len(pr)
        for bits in itertools.product([0,1],repeat=s):
            X=frozenset(p[b] for p,b in zip(pr,bits))
            e=max(sum(min(len(K&X),len(K-X)) for K in Q) for Q in R)
            if e<=s-1: return True
    if T6ON:
        for J in P:
            if len(J)!=3: continue
            P2=F([I for I in P if I!=J]); allsing=all(len(I)==1 for I in P2)
            nf=[]; good=True
            for Q in R:
                Q2=rest(Q,J)
                if not P2 or allsing or leq(P2,Q2):
                    if not any(K<=J and len(K)<=2 for K in Q): good=False;break
                else: nf.append(Q2)
            if good and (not nf or ok(G-J,P2,frozenset(nf))): return True
    for k in range(1,len(G)):
        for S in itertools.combinations(sorted(G),k):
            S=frozenset(S); P2=rest(P,S)
            if all(len(I)==1 for I in P2): continue
            R2=frozenset(rest(Q,S) for Q in R)
            if any(leq(P2,Q2) for Q2 in R2): continue
            if ok(G-S,P2,R2): return True
    return False
if __name__=='__main__':
    d=int(sys.argv[1]); T6ON=sys.argv[2]=='1'; T7ON=sys.argv[3]=='1'
    G=frozenset(range(1,d+1)); allp=[F(p) for p in setparts(sorted(G))]
    fails=[]; cnt=0
    for P in allp:
        Rm=frozenset(Q for Q in allp if not leq(P,Q))
        if not Rm: continue
        cnt+=1
        if not ok(G,P,maxi(Rm)): fails.append('|'.join(''.join(map(str,sorted(J))) for J in sorted(P,key=min)))
    print('d=%d T6=%s T7=%s: %d partitions P checked, fails:'%(d,T6ON,T7ON,cnt),fails)
