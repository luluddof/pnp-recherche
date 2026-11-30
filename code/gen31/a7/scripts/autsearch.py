# Search C4-free graph on n vertices with min degree >= d, invariant under a given permutation sigma.
import sys, itertools, time, json
from pysat.formula import IDPool
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
def run(n,d,sigma,name,solver='cadical195',maxdeg=None):
    pool=IDPool()
    def orb_pair(a,b):
        best=None; x,y=a,b
        seen=[]
        for _ in range(200):
            p=(min(x,y),max(x,y)); seen.append(p)
            x,y=sigma[x],sigma[y]
            if (x,y)==(a,b) or (y,x)==(a,b): break
        return min(seen)
    ev={}
    for a,b in itertools.combinations(range(n),2):
        ev[a,b]=pool.id(('o',orb_pair(a,b)))
    def E(a,b): return ev[(a,b) if a<b else (b,a)]
    # vertex orbit reps
    reps=[]; seen=set()
    for v in range(n):
        if v in seen: continue
        reps.append(v); x=v
        while x not in seen: seen.add(x); x=sigma[x]
    cls=[]
    # pair orbit reps for C4
    preps=set(orb_pair(a,b) for a,b in itertools.combinations(range(n),2))
    for (a,b) in preps:
        com=[(E(a,c),E(b,c)) for c in range(n) if c not in (a,b)]
        aux=[]
        for c,(x,y) in enumerate(com):
            if x==y:  # same orbit variable: common nbr iff x
                aux.append(x); continue
            t=pool.id(('t',a,b,c)); cls.append([-x,-y,t]); aux.append(t)
        cls+=CardEnc.atmost(lits=aux,bound=1,vpool=pool,encoding=EncType.seqcounter).clauses
    for v in reps:
        lits=[E(v,u) for u in range(n) if u!=v]
        cls+=CardEnc.atleast(lits=lits,bound=d,vpool=pool,encoding=EncType.seqcounter).clauses
        if maxdeg: cls+=CardEnc.atmost(lits=lits,bound=maxdeg,vpool=pool,encoding=EncType.seqcounter).clauses
    t=time.time()
    with Solver(name=solver,bootstrap_with=cls) as s:
        r=s.solve(); dt=time.time()-t
        print(name,'n=%d d=%d'%(n,d),'SAT' if r else 'UNSAT','%.1fs'%dt,flush=True)
        if r:
            m=set(l for l in s.get_model() if l>0)
            adj=[set() for _ in range(n)]
            for (a,b),v in ev.items():
                if v in m: adj[a].add(b); adj[b].add(a)
            degs=[len(x) for x in adj]
            c4=any(len(adj[a]&adj[b])>=2 for a,b in itertools.combinations(range(n),2))
            print('  check: mindeg',min(degs),'maxdeg',max(degs),'C4',c4,flush=True)
            json.dump([sorted(x) for x in adj],open('../aut_%s_%d.json'%(name,n),'w'))
        return r
def cyc_perm(n,order,fixed):
    sigma=list(range(n)); k=(n-fixed)//order
    for o in range(k):
        for t in range(order): sigma[o*order+t]=o*order+(t+1)%order
    return sigma
if __name__=='__main__':
    n=int(sys.argv[1]); d=int(sys.argv[2]); order=int(sys.argv[3]); fixed=int(sys.argv[4])
    assert (n-fixed)%order==0
    run(n,d,cyc_perm(n,order,fixed),'Z%d_f%d'%(order,fixed),maxdeg=int(sys.argv[5]) if len(sys.argv)>5 else None)
