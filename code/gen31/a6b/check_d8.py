# independent check of the d=8 strategy: P=12|34|56|78, exps (0,1,1,2)/6, X={4,6,8}, part order 34,78,56,12.
from fractions import Fraction as Fr
from rmax import *
P=parse('12|34|56|78'); R=rmax(P,8)
part={0:0,1:0,2:1,3:1,4:2,5:2,6:3,7:3}; ex=[Fr(0),Fr(1,6),Fr(1,6),Fr(2,6)]
order=[1,3,2,0]; pos={p:i for i,p in enumerate(order)}
X={3,5,7}; e=[ex[part[j]] for j in range(8)]
tgt=sum(ex[i] for i,J in enumerate(P) if 0<len(J&X)<len(J))
theta=Fr(1,6); bad=[]; nk=0
for Q in R:
    fl=sum(min(sum(e[j] for j in K if j in X),sum(e[j] for j in K if j not in X)) for K in Q)
    if tgt-fl>=theta: continue
    ok=None
    for K in Q:
        for j in K:
            S=[i for i in K if i!=j]
            if all(pos[part[i]]<pos[part[j]] for i in S) and 1-sum(e[i] for i in S)>=theta: ok=(fmt([K]),j+1)
    if ok: nk+=1
    else: bad.append(fmt(Q))
print('target exp',tgt,'| types needing kill:',nk,'| unkillable:',bad,'| total',len(R))
