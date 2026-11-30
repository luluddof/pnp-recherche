from moves2 import *
G=frozenset(range(1,7)); P=norm([{1,2},{3,4},{5,6}])
parts=[norm(p) for p in set_partitions(G)]
Rm=maximal(frozenset(Q for Q in parts if not finer(P,Q)))
def typ(Q):
    s=sorted(len(b) for b in Q)
    if 1 in s: return 'sing'
    if s==[3,3]:
        return '33split' if any(any(J<=b for J in P) for b in Q) else '33transv'
    return '42cross'
from collections import Counter
print(Counter(typ(Q) for Q in Rm))
import itertools
kinds=['sing','33split','33transv','42cross']
for drop in itertools.chain.from_iterable(itertools.combinations(kinds,i) for i in range(1,4)):
    R=frozenset(Q for Q in Rm if typ(Q) not in drop)
    r=prove(G,P,R)
    print('drop',drop,'->','OK '+r[:60] if r else 'FAIL', flush=True)
