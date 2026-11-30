import sympy as sp
a,Q,x=sp.symbols('a Q x'); M=6
b=lambda n:(1+a)*Q**n
lam=lambda n:-a*Q**(n-1)*(1-Q**n)
v=sp.Integer(1)
for n in range(M,-1,-1):
    v=1-b(n)*x-lam(n+1)*x**2/v
ser=sp.series(1/v,x,0,M).removeO()
def qb(n,k):
    return sp.prod([(1-Q**(n-i))/(1-Q**(i+1)) for i in range(k)])
print([sp.simplify(ser.coeff(x,n)-sum(qb(n,k)*a**k for k in range(n+1)))==0 for n in range(M)])
