# Decide over F2 whether Rrk_R(Delta_P) <= k, by SAT over all multisets of partition types.
import sys, itertools
from pysat.solvers import Solver
def parse(s): return [tuple(int(c)-1 for c in b) for b in s.split('|')]
def run(Ps, Rs, n, k, solver='cadical153', verbose=False):
    P=parse(Ps); R=[parse(q) for q in Rs]; d=sum(len(b) for b in P)
    X=list(itertools.product(range(n),repeat=d))
    def delta(x): return all(len(set(x[j] for j in b))==1 for b in P)
    for types in itertools.combinations_with_replacement(range(len(R)),k):
        nv=[0]
        def new(): nv[0]+=1; return nv[0]
        cl=[]; facs=[]
        for t in types:
            Q=R[t]; f=[]
            for b in Q:
                f.append((b,{v:new() for v in itertools.product(range(n),repeat=len(b))}))
            facs.append(f)
        for x in X:
            prods=[]
            for f in facs:
                lits=[tab[tuple(x[j] for j in b)] for b,tab in f]
                p=new(); prods.append(p)
                for l in lits: cl.append([-p,l])
                cl.append([p]+[-l for l in lits])
            tgt=1 if delta(x) else 0
            # XOR(prods)=tgt
            for signs in itertools.product([0,1],repeat=len(prods)):
                if sum(signs)%2!=tgt:  # forbid this assignment
                    cl.append([(-p if s else p) for p,s in zip(prods,signs)])
        with Solver(name=solver,bootstrap_with=cl) as s:
            r=s.solve()
        if verbose: print(types,[ '|'.join(''.join(str(j+1) for j in b) for b in R[t]) for t in types], r, flush=True)
        if r: return types
    return None
if __name__=='__main__':
    Ps=sys.argv[1]; Rs=sys.argv[2].split(','); n=int(sys.argv[3]); k=int(sys.argv[4])
    print(Ps,Rs,'n=%d k=%d'%(n,k),'SAT' if run(Ps,Rs,n,k,verbose=len(sys.argv)>5) else 'UNSAT(all type multisets)')
