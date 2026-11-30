import sympy as sp, flint
Q,r,P=sp.symbols('Q r P')
def poch(a,b,n):
    out=sp.Integer(1)
    for i in range(n): out*= (1-a*b**i)
    return out
for k in range(0,13):
    L=sum(r**n*poch(Q**k,1/Q,n) for n in range(k+1))
    R=sum(Q**(n-k)*poch(Q**-k,Q,n)*poch(r*Q,Q,n) for n in range(k+1))
    assert sp.simplify(sp.expand((L-R)*Q**(k*k+2*k+5)))==0, k
print("T_k ok k<=12")
# D_N divisible by (P;Q)_{N+1}, N<=7, exact division over Z[P,Q,Qinv,r]
for N in range(0,8):
    D=sum(r**n*poch(1/P,1/Q,n)-P*Q**n*poch(P,Q,n)*poch(r*Q,Q,n) for n in range(N+1))
    num=sp.expand(D*P**N*Q**(N*N+N))
    quo,rem=sp.div(sp.Poly(num,P,r,Q), sp.Poly(sp.expand(poch(P,Q,N+1)),P,r,Q))
    # check rem == 0 in Q(Q)[P]
    qq,rr=sp.div(sp.Poly(num,P,domain=sp.QQ.frac_field(Q,r)), sp.Poly(sp.expand(poch(P,Q,N+1)),P,domain=sp.QQ.frac_field(Q,r)))
    print(N, rr.is_zero)
