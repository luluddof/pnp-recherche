# Exact refutation of count vectors via "ordered kills + restricted flattening" (Proposition KF in notes).
import itertools, sys
from rmax import *
PAIRS=[(0,1),(2,3),(4,5)]; PAIROF={0:0,1:0,2:1,3:1,4:2,5:2}
XS=[frozenset(p[b] for p,b in zip(PAIRS,bits)) for bits in itertools.product([0,1],repeat=3)]
def killopts(Q,stage):  # stage[pair] = order index; returns list of (target coord, source coords)
    out=[]
    for K in Q:
        for j in K:
            S=[i for i in K if i!=j]
            if all(stage[PAIROF[i]]<stage[PAIROF[j]] for i in S): out.append((j,tuple(S)))
    return out
def refute(R,counts,n):
    """return a certificate if counts refuted (impossible), else None"""
    for order in itertools.permutations(range(3)):
        stage={p:i for i,p in enumerate(order)}
        kos=[[None]+killopts(Q,stage) for Q in R]
        active=[i for i in range(len(R)) if counts[i]>0]
        for choice in itertools.product(*[kos[i] for i in active]):
            # dims: process pairs in order
            def dims_iter():
                # yields dims dict pair->dim
                for d0 in range(1,n+1):
                    yield from rec(1,{order[0]:d0})
            def rec(t,dims):
                if t==3: yield dims; return
                p=order[t]; cod=0
                for i,ch in zip(active,choice):
                    if ch is None: continue
                    j,S=ch
                    if PAIROF[j]==p:
                        c=counts[i]
                        for s in S: c*=dims[PAIROF[s]]
                        cod+=c
                mx=n-cod
                for d in range(1,mx+1):
                    dd=dict(dims); dd[p]=d
                    yield from rec(t+1,dd)
            # kills into first pair (no sources only)
            cod0=0; ok=True
            for i,ch in zip(active,choice):
                if ch is not None and PAIROF[ch[0]]==order[0]:
                    if ch[1]: ok=False
                    cod0+=counts[i]
            if not ok: continue
            for dims in dims_iter():
                if dims[order[0]]>n-cod0: continue
                e=[dims[PAIROF[j]] for j in range(6)]
                for X in XS:
                    tgt=1
                    for t,(i,j) in enumerate(PAIRS):
                        if (i in X)!=(j in X): tgt*=dims[t]
                    tot=0
                    for i,ch in zip(active,choice):
                        if ch is not None: continue
                        r=1
                        for K in R[i]:
                            a=1;b=1
                            for j in K:
                                if j in X: a*=e[j]
                                else: b*=e[j]
                            r*=min(a,b)
                        tot+=counts[i]*r
                        if tot>=tgt: break
                    if tot<tgt: return (order,[None if c is None else c for c in choice],dims,sorted(X))
    return None
def comps(k,m):
    if m==1: yield (k,); return
    for i in range(k+1):
        for r in comps(k-i,m-1): yield (i,)+r
if __name__=='__main__':
    R=[parse(q) for q in sys.argv[1].split(',')]
    n=int(sys.argv[2]); kmax=int(sys.argv[3])
    for k in range(1,kmax+1):
        surv=[c for c in comps(k,len(R)) if min(c)>0 and refute(R,c,n) is None]
        print('n=%d k=%d survivors(all types present):'%(n,k),surv[:10],len(surv),flush=True)
        if surv: break
