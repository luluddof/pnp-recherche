# independent check of A207569 (a),(b),(c), A215066, and generic Key Lemma, exact arithmetic
import flint, sys
from flint import fmpq_series as S, fmpq
N=int(sys.argv[1]) if len(sys.argv)>1 else 120
flint.ctx.cap=N
def ser(c): return S(c,prec=N)
x=ser([0,1]); one=ser([1])
q=one+x; p=1/q
def val(s):
    assert len(s.coeffs())<=N
    if len(s.coeffs())<N and any(s.coeffs()): pass
    c=s.coeffs()
    for i,v in enumerate(c):
        if v!=0: return i
    return N
# definition
G=ser([0]); t=one
for n in range(0,N+2):
    G+=t; t=t*(q**(2*n+1)-one)
# (a)
A=ser([0]); t=one; mp=-p
for n in range(0,2*N+4):
    A+= t if n%2==0 else -t
    t=t*(one+mp**(n+1))
print("(a) diff val",val(A-G))
# (b)
B=ser([0]); t=one; mq=-q
for n in range(0,N+4):
    term=q**(n+1)*t*t
    B+= term if n%2==0 else -term
    t=t*(one+mq**(n+1))
print("(b) diff val",val(B-G))
# (c)
C=ser([0]); t=one
for n in range(0,2*N+4):
    C+=p**(n+1)*t
    t=t*(one+mp**(n+1))
C=(one+C)*fmpq(1,2)
print("(c) diff val",val(C-G))
data=[1,1,3,18,151,1640,21825,343763,6253234,128993019,2975165831,75866604098,2119310099700,64361149952242,2111222815441491,74391641880144734,2802300974537717340,112379709083552152423,4780136025081921948194,214954914688567198802759]
print("data match", [int(c) for c in G.coeffs()[:20]]==data)
# generic Key Lemma test: P,Q units = 1+O(x), r arbitrary
def keylemma(P,Q,r,M):
    L=ser([0]); R=ser([0]); iP=1/P; iQ=1/Q
    tL=one; tR=one; tr=one
    for n in range(M):
        L+=r**n*tL; R+=P*Q**n*tR*tr
        tL=tL*(one-iP*iQ**n); tR=tR*(one-P*Q**n); tr=tr*(one-r*Q**(n+1))
    return val(L-R)
P=(one+2*x)/(one-x*x); Q=one+3*x+x*x; r=ser([5,1,-2])
print("generic KL val", keylemma(P,Q,r,N+5))
print("generic KL val2", keylemma(one/(one+x)**3, (one-x)**2, ser([fmpq(-7,3),0,1]),N+5))
# A215066: e.g.f. at x=e^t-1
print([int(c) for c in G.coeffs()[:22]])
print("sanity", val(A-G+x**17), val(keylemma(P,Q,r,N+5) and (A-G) + 3*x**(N-1)))
