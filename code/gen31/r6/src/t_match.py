# test own matching vs networkx on random subgraphs
import numpy as np, networkx as nx
from r6match import *
from r6lib import my_edges
lr=edge_lr(6); E=my_edges(6); rng=np.random.default_rng(0)
for t in range(300):
    p=rng.uniform(0.2,0.9); X=(rng.random((1,192))<p).astype(np.uint8)
    m=masks(X,lr,32)[0]
    G=nx.Graph(); G.add_nodes_from([('L',i) for i in range(32)]+[('R',i) for i in range(32)])
    for e in np.nonzero(X[0])[0]: G.add_edge(('L',lr[e][0]),('R',lr[e][1]))
    ref=len(nx.bipartite.maximum_matching(G,top_nodes=[('L',i) for i in range(32)]))//2
    got=nu_many(m,np.ones((1,32),dtype=np.uint64)*np.uint64(2**32-1),32,99,True)[0]
    assert ref==got,(ref,got)
print('ok')
