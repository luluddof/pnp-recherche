import itertools, sys
from check import valid
def blowup(sizes, redpairs):
    blk=[]; 
    for k,s in enumerate(sizes): blk+= [k]*s
    n=len(blk); col={}
    for i,j in itertools.combinations(range(n),2):
        col[(i,j)] = 1 if frozenset((blk[i],blk[j])) in redpairs else 0
    return col,n
b=int(sys.argv[1]); t=(b-1)//2
cycles=set()
for p in itertools.permutations(range(5)):
    cyc=frozenset(frozenset((p[i],p[(i+1)%5])) for i in range(5))
    cycles.add(cyc)
for cyc in cycles:
    for sizes in set(itertools.permutations([t]*4+[t-1])) if b%2 else [None]:
        col,n=blowup(sizes,cyc)
        ok=valid(col,n,('K',3),b)
        if ok[0]: print('OK',sorted(tuple(sorted(e)) for e in cyc),sizes)
