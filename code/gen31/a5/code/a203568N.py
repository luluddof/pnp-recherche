import sys
sys.path.insert(0, sys.path[0])
import ps
from ps import *
N=150; ps.setN(N)
f=[0]*N
for k in range(1,N):
    for e,s in ((k*(3*k-1)//2,1),(k*(3*k+1)//2,-1)):
        if e<N: f[e]+=s
ok=True
for NN in range(1,8):
    P=[0]*N
    for i in range(1,NN):
        tt=mono((-1)**(i+1),i)
        for j in range(i+1,NN): tt=add(tt,shift(tt,2*j))
        P=add(P,tt)
    S=[0]*N; den=one()
    for n in range(1,N):
        e=2*NN*n-NN
        if e>=N: break
        den=mul_1m(den,-1,2*n-1)
        S=add(S,scal((-1)**(n+NN),mul(mono(1,e),inv(den))))
    R=add(P,S)
    for j in range(1,NN): R=div_1m(R,-1,2*j)
    ok = ok and (R==f)
    print(NN, R==f, [i for i,c in enumerate(P) if c][:12])
