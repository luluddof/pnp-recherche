import sympy as sp
P,Q,r=sp.symbols('P Q r')
def poch(a,q,n):
    return sp.prod([(1-a*q**k) for k in range(n)]) if n>0 else sp.Integer(1)
for N in range(0,5):
    S1=sum(r**n*poch(1/P,1/Q,n) for n in range(N+1))
    S2=sum(P*Q**n*poch(P,Q,n)*poch(r*Q,Q,n) for n in range(N+1))
    D=sp.factor(sp.simplify(S1-S2))
    print(N, D)
