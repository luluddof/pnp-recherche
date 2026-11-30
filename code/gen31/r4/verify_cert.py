# independent verifier of exactlb certificates (soundness check). Coordinates 0..5, pairs (0,1),(2,3),(4,5).
import sys
sys.path.insert(0,'/home/user/pnp-recherche/code/gen31/a6b'); sys.dont_write_bytecode=True
from exactlb import refute, comps
TYPES=['123|456','125|346','134|256','13|2456','14|2356']
R=[[set(int(c)-1 for c in b) for b in t.split('|')] for t in TYPES]
pairof=lambda j:j//2
def check(counts,cert,n):
    order,choice,dims,X=cert; X=set(X); stage={p:i for i,p in enumerate(order)}
    act=[i for i in range(5) if counts[i]>0]; assert len(choice)==len(act)
    cod=[0,0,0]
    for i,ch in zip(act,choice):
        if ch is None: continue
        j,S=ch; S=set(S)
        assert any(K==S|{j} for K in R[i]) and j not in S, 'bad kill block'
        assert all(stage[pairof(s)]<stage[pairof(j)] for s in S), 'order'
        c=counts[i]
        for s in S: c*=dims[pairof(s)]
        cod[pairof(j)]+=c
    for p in range(3): assert 1<=dims[p]<=n-cod[p], 'dims'
    assert all(len(X&{2*p,2*p+1})==1 for p in range(3))
    tgt=dims[0]*dims[1]*dims[2]
    tot=0
    for i,ch in zip(act,choice):
        if ch is not None: continue
        r=1
        for K in R[i]:
            a=1;b=1
            for j in K:
                if j in X: a*=dims[pairof(j)]
                else: b*=dims[pairof(j)]
            r*=min(a,b)
        tot+=counts[i]*r
    assert tot<tgt,(tot,tgt)
    return tot,tgt
def W(c,n):
    a,b,cc,d,e=c
    S1=lambda s,rho: (s==1 and 2*rho<n) or (s>=2 and (s*s+s+1)*rho<n)
    if (S1(a,a+b) or S1(b,a+b)) and cc+d+e<n: return 'W1'
    if (S1(b,b+cc) or S1(cc,b+cc)) and a+d+e<n: return 'W2'
for n in range(5,10):
    nkf=nw=0; surv=[]
    for k in range(5,n):
        for c in comps(k,5):
            if min(c)==0: continue
            cert=refute(R and [frozenset(K) for K in []] or [[frozenset(K) for K in Q] for Q in R],c,n)
            if cert is not None: check(c,cert,n); nkf+=1
            elif W(c,n): nw+=1; print(' n=%d %s by %s'%(n,c,W(c,n)))
            else: surv.append(c)
    print('n=%d: KF certs verified %d, W-rule %d, survivors %s'%(n,nkf,nw,surv),flush=True)
