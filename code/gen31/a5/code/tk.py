import sympy as sp
Q,r=sp.symbols('Q r')
def poch(a,q,n): return sp.prod([(1-a*q**j) for j in range(n)]) if n>0 else sp.Integer(1)
for k in range(0,7):
    L=sum(r**n*poch(Q**k,1/Q,n) for n in range(k+1))
    R=sum(Q**(n-k)*poch(Q**(-k),Q,n)*poch(r*Q,Q,n) for n in range(k+1))
    print(k, sp.simplify(L-R)==0)
# divisibility D_N by (P;Q)_{N+1}, N<=6
P=sp.symbols('P')
for N in range(0,7):
    S1=sum(r**n*poch(1/P,1/Q,n) for n in range(N+1))
    S2=sum(P*Q**n*poch(P,Q,n)*poch(r*Q,Q,n) for n in range(N+1))
    num=sp.numer(sp.together(S1-S2))
    qq,rem=sp.div(sp.expand(num), sp.expand(poch(P,Q,N+1)), P)
    print('N',N,'rem==0', sp.simplify(rem)==0)
