import sys, random
sys.path.insert(0, sys.argv[1])
from moves import *
def parseP(s): return norm([frozenset(int(c) for c in b) for b in s.split('|')])
d=6; G=frozenset(range(1,d+1))
parts=[norm(p) for p in set_partitions(G)]
for Ps in sys.argv[2:]:
    P=parseP(Ps)
    Rm=maximal(frozenset(Q for Q in parts if not finer(P,Q)))
    found=set()
    random.seed(1)
    for trial in range(12):
        R=list(Rm); random.shuffle(R); cur=set(R)
        for Q in R:
            c2=cur-{Q}
            if c2 and not prove(G,P,frozenset(c2)): cur=c2
        key=canon(G,P,cur)
        if key not in found:
            found.add(key); print(Ps,'minimal failing R:',sorted(fmt(Q) for Q in cur), flush=True)
