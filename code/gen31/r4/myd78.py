from myrmax import *
# ---- d=7 Theorem 4: P=12|34|567; ALL admissible Q (not just max)
P=[frozenset({1,2}),frozenset({3,4}),frozenset({5,6,7})]
R,adm=rmax(P,7); print('d=7 |adm|=',len(adm),'|Rmax|=',len(R))
assert all(any(finer(Q,M) for M in R) for Q in adm)
tog=[Q for Q in adm if any({3,4}<=K for K in Q)]
bad=[];maxcost=0
for Q in tog:
    best=None
    for K in Q:
        for j in K:
            if (j in (1,2) and K<= {3,4,j}) or (j in (5,6,7) and K&{5,6,7}=={j}):
                c=len(K&{3,4})  # cost exponent in p (1,2 are points; sources never in 567 by construction)
                assert not ((K-{j})&{5,6,7})
                best=c if best is None else min(best,c)
    if best is None: bad.append(fmt(Q))
    else: maxcost=max(maxcost,best)
print('d=7: admissible with 3,4 together:',len(tog),'(in Rmax:',sum(1 for Q in R if any({3,4}<=K for K in Q)),') unkillable:',bad,'max cost exp',maxcost)
# separated types: rank<=1 in (x3,x4) after fixing others: trivially since 3,4 in distinct blocks
# ---- d=8 Theorem 5
P=[frozenset({1,2}),frozenset({3,4}),frozenset({5,6}),frozenset({7,8})]
R,adm=rmax(P,8); print('d=8 |Rmax|=',len(R))
part={1:0,2:0,3:1,4:1,5:2,6:2,7:3,8:3}; ex=[0,1,1,2]; e={j:ex[part[j]] for j in part}
X={4,6,8}; tgt=sum(ex[i] for i,J in enumerate(P) if 0<len(J&X)<len(J)); print('target exp (units p):',tgt)
order=[1,3,2,0]; pos={p:i for i,p in enumerate(order)}
nsmall=0;nkill=0;bad=[];worst=0
for Q in R:
    if fl(Q,X,e)<=tgt-1: nsmall+=1; continue
    c=None
    for K in Q:
        for j in K:
            S=K-{j}
            if all(pos[part[i]]<pos[part[j]] for i in S):
                cost=sum(e[i] for i in S)
                if cost<=5: c=cost if c is None else min(c,cost)
    if c is None: bad.append(fmt(Q))
    else: nkill+=1; worst=max(worst,c)
print('d=8: flat<=p^3:',nsmall,' killable (cost<=p^5):',nkill,' worst cost exp',worst,' bad:',bad)
