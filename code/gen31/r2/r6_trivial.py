import flint
from flint import fmpq_series as S, fmpq
N=300; flint.ctx.cap=N
one=S([1],prec=N); x=S([0,1],prec=N)
def mono(e): c=[0]*(e+1); c[e]=1; return S(c,prec=N)
def iszero(s): return all(c==0 for c in s.coeffs())
# A053253: omega via definition sum q^{2n(n+1)}/((q;q^2)_{n+1})^2
def oddp(n):
    r=one
    for k in range(n): r=r*(one-mono(2*k+1))
    return r
om=S([0],prec=N)
n=0
while 2*n*(n+1)<N:
    om+=mono(2*n*(n+1))/oddp(n+1)**2; n+=1
bala=S([0],prec=N); n=0
while 3*n+1<N:
    bala+=mono(3*n+1)/oddp(n+1); n+=1
bala=(one+bala)/(one-x)
print("A053253:", iszero(om-bala))
# A113411 definition by divisors
def chi(d): return 1 if d%8 in (1,3) else -1
a=[sum(chi(d) for d in range(1,2*n+2) if (2*n+1)%d==0) for n in range(N)]
A=S(a,prec=N)
c1=S([0],prec=N)
for n in range(N):
    c1+=(-1)**(n*(n-1)//2)*mono(n)/(one-mono(2*n+1))
print("A113411 (i):", iszero(c1-A))
# (ii) sum_{n in Z} (-1)^n x^{2n}/(1-x^{4n+1}); negative n: x^{-2k}/(1-x^{-(4k-1)}) = -x^{4k-1-2k}/(1-x^{4k-1})
c2=S([0],prec=N)
for n in range(0,N):
    if 2*n<N: c2+=(-1)**n*mono(2*n)/(one-mono(4*n+1))
for k in range(1,N):
    e=2*k-1
    if e<N: c2+=-(-1)**k*mono(e)/(one-mono(4*k-1))
print("A113411 (ii):", iszero(c2-A))
c3=S([0],prec=N)
for n in range(0,N):
    if 2*n+1<N: c3+=(-1)**n*mono(2*n+1)/(one-mono(4*n+3))
for k in range(1,N):
    # x^{-2k+1}/(1-x^{-(4k-3)}) = -x^{4k-3-2k+1}/(1-x^{4k-3})
    e=2*k-2
    if e<N: c3+=-(-1)**k*mono(e)/(one-mono(4*k-3))
print("A113411 (iii):", iszero(c3-A))
# A292042: Re((ix;x)_inf): product over k of (1 - i x^k): track real & imag parts
re,im=one,S([0],prec=N)
for k in range(1,N):
    # (re + i im)(1 - i x^k) = re + im x^k + i(im - re x^k)
    re,im=re+im*mono(k), im-re*mono(k)
def qp(n):
    r=one
    for k in range(1,n+1): r=r*(one-mono(k))
    return r
b=S([0],prec=N); n=0
while n*(n-1)//2<N:
    b+=(-1)**(n*(n-1)//2)*mono(n*(n-1)//2)/qp(n); n+=1
print("A292042:", iszero(re-b*fmpq(1,2)), [int(c) for c in re.coeffs()[:12]])
