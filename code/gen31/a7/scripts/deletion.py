import sys, itertools
from graphs import er, hs, check
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from pysat.solvers import Solver
def search(adj, N, d, name):
    n=len(adj); k=n-N
    pool=IDPool(); x=[pool.id(('x',i)) for i in range(n)]
    cls=[]
    cls+=CardEnc.equals(lits=x,bound=k,vpool=pool,encoding=EncType.seqcounter).clauses
    for v in range(n):
        allow=len(adj[v])-d
        if allow<0: cls.append([x[v]]); continue
        if allow>=len(adj[v]): continue
        c=CardEnc.atmost(lits=[x[u] for u in adj[v]],bound=allow,vpool=pool,encoding=EncType.seqcounter).clauses
        cls+=[cl+[x[v]] for cl in c]
    with Solver(name='cadical195',bootstrap_with=cls) as s:
        r=s.solve()
        if r:
            m=set(l for l in s.get_model() if l>0)
            dele=[i for i in range(n) if x[i] in m]
            keep=[i for i in range(n) if i not in dele]
            print(name,'N=%d d=%d'%(N,d),'SAT deleted',dele,'check',check(adj,keep)); return keep
        else:
            print(name,'N=%d d=%d'%(N,d),'UNSAT'); return None
h=hs()
for N in range(40,50): search(h,N,6,'HS')
for q,d0 in ((7,7),(8,8)):
    a,ab=er(q)
    for N in range(len(a)-1,len(a)-q-4,-1): search(a,N,d0,'ER%d'%q)
a,ab=er(7)
for N in range(45,49): search(a,N,6,'ER7')
