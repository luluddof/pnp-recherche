import flint
from flint import fmpq_series as S, fmpq_poly
N=400; flint.ctx.cap=N
one=S([1],prec=N); x=S([0,1],prec=N)
def mono(e): c=[0]*(e+1); c[e]=1; return S(c,prec=N)
def iszero(s): return all(c==0 for c in s.coeffs())
F=[0]*N
k=0
while k*(3*k+1)//2<N:
    e=k*(3*k+1)//2; F[e]+=1
    if e+2*k+1<N: F[e+2*k+1]-=1
    k+=1
F=S(F,prec=N)
# conj 1 from n=1
den=one; B=S([0],prec=N)
for n in range(1,N//2+2):
    den=den*(one+mono(2*n-1))
    if 2*n-1<N: B+=(-1)**n*mono(2*n-1)/den
print("A143062-1 (from n=1):", iszero(one+B-F))
print("A203568:", iszero((one-F)-(-B)))
# conj 2
den=one; Ssum=S([0],prec=N)
for n in range(0,N//3+2):
    if n>0: den=den*(one+mono(2*n))
    if 3*n<N: Ssum+=(-1)**n*mono(3*n)/den
print("A143062-2:", iszero((2*one-Ssum)/(one+x)-F))
# general N family with explicit P
for NN in range(1,10):
    Ppoly=S([0],prec=N)
    for i in range(1,NN):
        pr=mono(i)*(-1)**(i+1)
        for j in range(i+1,NN): pr=pr*(one+mono(2*j))
        Ppoly+=pr
    den=one; sm=S([0],prec=N)
    for n in range(1,N):
        den=den*(one+mono(2*n-1))
        e=2*NN*n-NN
        if e>=N: break
        sm+=(-1)**(n+NN)*mono(e)/den
    pre=one
    for j in range(1,NN): pre=pre*(one+mono(2*j))
    ok=iszero((sm+Ppoly)/pre-(one-F))
    print("A203568 family N=",NN,ok, [int(c) for c in Ppoly.coeffs()] if NN<=4 else "")
print("sanity", iszero(F-F), iszero(F+mono(N-1)-F), len(F.coeffs()), [int(c) for c in F.coeffs()[:16]])
print("A118301 etc not rechecked here")
