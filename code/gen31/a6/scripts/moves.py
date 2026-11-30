# Search for derivations of Phi(P,R) using moves T1 (singleton-block annihilation) and T3' (partial slicing).
import sys, itertools
from functools import lru_cache
sys.setrecursionlimit(10000)

def set_partitions(elems):
    elems=list(elems)
    if not elems: yield []; return
    first=elems[0]
    for p in set_partitions(elems[1:]):
        for i in range(len(p)):
            yield p[:i]+[p[i]|{first}]+p[i+1:]
        yield p+[frozenset([first])]

def norm(p): return frozenset(frozenset(b) for b in p)
def finer(P,Q):  # P <= Q : every block of P inside a block of Q
    return all(any(b<=c for c in Q) for b in P)
def restrict(Q,S):  # remove elements of S
    return norm([b-S for b in Q if b-S])
def maximal(R):
    R=set(R); return frozenset(Q for Q in R if not any(Q!=Q2 and finer(Q,Q2) for Q2 in R))

def canon(G,P,R):
    # canonical relabel by brute force over permutations (small d)
    G=sorted(G); best=None
    for perm in itertools.permutations(range(len(G))):
        mp={G[i]:perm[i] for i in range(len(G))}
        f=lambda X: tuple(sorted(tuple(sorted(tuple(sorted(mp[x] for x in b)) for b in Qq)) for Qq in X))
        key=(f([P]),f(R))
        if best is None or key<best: best=key
    return best

memo={}
def prove(G,P,R,depth=0):
    # returns derivation string or None
    G=frozenset(G); R=maximal(R)
    assert R and all(not finer(P,Q) for Q in R)
    key=canon(G,P,R)
    if key in memo: return memo[key]
    memo[key]=None  # cycle guard
    res=None
    if len(P)==1: res='base'
    if res is None:
        psing={next(iter(b)) for b in P if len(b)==1}
        for Q in R:
            for b in Q:
                if len(b)==1 and next(iter(b)) not in psing:
                    R2=R-{Q}
                    if not R2: res='T1-empty'; break
                    sub=prove(G,P,R2,depth+1)
                    if sub: res='T1(%s)->%s'%(fmt(Q),sub); break
            if res: break
    if res is None:
        Gl=sorted(G)
        for k in range(1,len(Gl)):
            for S in itertools.combinations(Gl,k):
                S=frozenset(S)
                P2=restrict(P,S)
                if all(len(b)==1 for b in P2): continue
                R2=frozenset(restrict(Q,S) for Q in R)
                if any(finer(P2,Q2) for Q2 in R2): continue
                sub=prove(G-S,P2,R2,depth+1)
                if sub: res='S%s->%s'%(''.join(map(str,sorted(S))),sub); break
            if res: break
    memo[key]=res
    return res

def fmt(Q): return '|'.join(''.join(map(str,sorted(b))) for b in sorted(Q,key=lambda b:min(b)))

if __name__=='__main__':
    dmax=int(sys.argv[1])
    for d in range(2,dmax+1):
        G=frozenset(range(1,d+1))
        parts=[norm(p) for p in set_partitions(G)]
        seen=set(); nfail=0; ntot=0
        for P in parts:
            k=canon(G,P,[])
            if k in seen: continue
            seen.add(k)
            Rm=frozenset(Q for Q in parts if not finer(P,Q))
            if not Rm: continue
            Rm=maximal(Rm); ntot+=1
            r=prove(G,P,Rm)
            if not r: nfail+=1
            print(d,fmt(P),'|R_max|=%d'%len(Rm),'OK' if r else 'FAIL', (r or '')[:150])
        print('d=%d: %d P-types, %d fail'%(d,ntot,nfail), flush=True)
