import sys, random
from moves2 import *
import moves2
def parseP(s): return norm([frozenset(int(c) for c in b) for b in s.split('|')])
d=int(sys.argv[1]); G=frozenset(range(1,d+1))
parts=[norm(p) for p in set_partitions(G)]
P=parseP(sys.argv[2]); trials=int(sys.argv[3])
Rm=maximal(frozenset(Q for Q in parts if not finer(P,Q)))
print('R_max size',len(Rm), 'proved?', bool(prove(G,P,Rm)))
found=set(); random.seed(int(sys.argv[4]) if len(sys.argv)>4 else 1)
for trial in range(trials):
    R=list(Rm); random.shuffle(R); cur=set(R)
    for Q in R:
        c2=cur-{Q}
        if c2 and not prove(G,P,frozenset(c2)): cur=c2
    key=tuple(sorted(fmt(Q) for Q in cur))
    if key not in found:
        found.add(key); print('minimal failing R (%d):'%len(cur),key, flush=True)
