# Independent F2 SAT encoding (G31-R1): is Rrk_R(Delta_P) <= k over F2 ?  Type chosen by selector vars inside one SAT instance.
import sys, itertools, time
from pysat.solvers import Solver
from pysat.card import CardEnc
def parse(s): return [frozenset(int(c)-1 for c in b) for b in s.split('|')]
def allparts(lst):
    if not lst: yield []; return
    a=lst[0]
    for p in allparts(lst[1:]):
        yield [frozenset([a])]+p
        for i in range(len(p)): yield p[:i]+[p[i]|{a}]+p[i+1:]
def leq(P,Q): return all(any(J<=K for K in Q) for J in P)
def rmax(P,d):
    A=[q for q in allparts(list(range(d))) if not leq(P,q)]
    return [q for q in A if not any(q2!=q and leq(q,q2) for q2 in A)]
def decide(P,R,n,k):
    d=sum(len(J) for J in P); top=[0]
    def nv(): top[0]+=1; return top[0]
    cl=[]
    sel=[[nv() for q in R] for t in range(k)]
    for t in range(k):
        enc=CardEnc.equals(lits=sel[t],bound=1,top_id=top[0]); top[0]=max(top[0],enc.nv); cl+=enc.clauses
    for t in range(k-1):  # symmetry breaking: selected index nondecreasing
        for q in range(len(R)):
            for q2 in range(q):
                cl.append([-sel[t][q],-sel[t+1][q2]])
    tab=[[[{v:nv() for v in itertools.product(range(n),repeat=len(K))} for K in Q] for Q in R] for t in range(k)]
    Ks=[[sorted(K) for K in Q] for Q in R]
    for x in itertools.product(range(n),repeat=d):
        target=all(len({x[j] for j in J})==1 for J in P)
        vals=[]
        for t in range(k):
            v=nv(); vals.append(v); ps=[]
            for qi,Q in enumerate(R):
                lits=[sel[t][qi]]+[tab[t][qi][ki][tuple(x[j] for j in K)] for ki,K in enumerate(Ks[qi])]
                p=nv(); ps.append(p)
                for l in lits: cl.append([-p,l])
                cl.append([p]+[-l for l in lits])
            # v = OR ps (exactly one selector -> OR == XOR)
            for p in ps: cl.append([-p,v])
            cl.append([-v]+ps)
        for signs in itertools.product([0,1],repeat=k):
            if sum(signs)%2!=int(target):
                cl.append([(-v if s else v) for v,s in zip(vals,signs)])
    with Solver(name='cadical153',bootstrap_with=cl) as S:
        r=S.solve()
    return r
if __name__=='__main__':
    Ps=sys.argv[1]; P=parse(Ps); d=sum(len(J) for J in P)
    R=rmax(P,d) if sys.argv[2]=='max' else [parse(q) for q in sys.argv[2].split(',')]
    for nk in sys.argv[3:]:
        n,k=map(int,nk.split(':')); t0=time.time()
        print(Ps,'|R|=%d'%len(R),'n=%d k=%d'%(n,k),'SAT' if decide(P,R,n,k) else 'UNSAT','%.1fs'%(time.time()-t0),flush=True)
