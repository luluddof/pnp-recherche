import itertools
def parse(s): return [frozenset(int(c)-1 for c in b) for b in s.split('|')]
def fmt(Q): return '|'.join(''.join(str(j+1) for j in sorted(K)) for K in sorted(Q,key=lambda K:min(K)))
def allparts(lst):
    if not lst: yield []; return
    a=lst[0]
    for p in allparts(lst[1:]):
        yield [frozenset([a])]+p
        for i in range(len(p)): yield p[:i]+[p[i]|{a}]+p[i+1:]
def leq(P,Q): return all(any(J<=K for K in Q) for J in P)
def rmax(P,d):
    A=[q for q in allparts(list(range(d))) if not leq(P,q)]
    return [q for q in A if not any(q2!=q and leq(q,q2) for q2 in A)]
