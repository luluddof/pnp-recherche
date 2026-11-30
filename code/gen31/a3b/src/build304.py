# from a (132,132) hit with nu=24 build a 304-edge Q7 graph (A ∪ B ∪ max independent set of A∩B) and verify independently
import sys,pickle,numpy as np,networkx as nx
from qc import *
RA,hits=pickle.load(open(sys.argv[1],'rb'))
E6,idx6=eindex(6); E7,idx7=eindex(7); h=64
for (ai,eA,bi,eB,nu,xb) in hits[:3]:
    xa=RA[ai][1]
    C=nx.Graph(); C.add_nodes_from(range(64)); C.add_edges_from([E6[e] for e in range(192) if xa[e] and xb[e]])
    mm=nx.bipartite.maximum_matching(C,top_nodes=[v for v in range(64) if bin(v).count('1')%2==0])
    cover=nx.bipartite.to_vertex_cover(C,mm,top_nodes=[v for v in range(64) if bin(v).count('1')%2==0])
    I=[v for v in range(64) if v not in cover]
    edges=[E6[e] for e in range(192) if xa[e]]+[(u+h,w+h) for e,(u,w) in enumerate(E6) if xb[e]]+[(v,v+h) for v in I]
    print('nu',nu,'|I|',len(I),'check (edges, C4 count):',check(7,edges))
    open(f'../q7_304_from_pair.txt','w').write('\n'.join(f'{u} {w}' for u,w in edges))
