# Independent checker: reconstruct full graph on (d-1)^2 vertices from a model of encd, check C4-free & degrees
import sys, itertools
sys.path.insert(0,'.')
from encd import build
def full_graph(E, model, d=8):
    s_=d-3; n=(d-1)**2
    m=set(l for l in model if l>0)
    adj=[set() for _ in range(n)]
    def add(a,b): adj[a].add(b); adj[b].add(a)
    for u in range(1,d+1): add(0,u)
    for u in range(1,d+1,2): add(u,u+1)
    for u in range(1,d+1):
        for w in range(d+1+s_*(u-1),d+1+s_*u): add(u,w)
    for (a,b),var in E.items():
        if var in m: add(a,b)
    return adj
def check(adj):
    n=len(adj); degs=[len(a) for a in adj]
    for a,b in itertools.combinations(range(n),2):
        if len(adj[a]&adj[b])>=2: return n,min(degs),max(degs),'C4 found',(a,b)
    return n,min(degs),max(degs),'C4-free'
if __name__=='__main__':
    d=int(sys.argv[1]); slack=int(sys.argv[2]); case=sys.argv[3]
    from pysat.solvers import Solver
    pool,E,cls,B=build(case, lex=(case!='bare'), d=d, slack=slack, redundant=False)
    with Solver(name='cadical195',bootstrap_with=cls) as S:
        r=S.solve(); print('d',d,'slack',slack,'case',case,'SAT' if r else 'UNSAT')
        if r: print(check(full_graph(E,S.get_model(),d)))
