# independent checker (no project code): edges of Q7 given as "u v"; check hypercube edges, no duplicates, no 4-cycle.
import sys, itertools
ed=set()
for line in open(sys.argv[1]):
    if not line.strip(): continue
    u,v=map(int,line.split()); x=u^v
    assert 0<=u<128 and 0<=v<128 and x and x&(x-1)==0, (u,v)
    ed.add(frozenset((u,v)))
adj={v:set() for v in range(128)}
for e in ed:
    u,v=tuple(e); adj[u].add(v); adj[v].add(u)
# any 4-cycle in a bipartite graph: two vertices with >=2 common neighbours
c4=sum(1 for a,b in itertools.combinations(range(128),2) if len(adj[a]&adj[b])>=2)
print('edges',len(ed),'pairs with >=2 common nbrs (C4s)',c4)
