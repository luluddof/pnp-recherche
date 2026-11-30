import sympy as sp
t,u,x=sp.symbols('t u x')
def L(n):  # 1/(1 - a1/(1 - a2/ ... (1 - a_n)))
    v=sp.Integer(1)
    for k in range(n,0,-1):
        v=1-t*x**k*(1+u*x**k)/v
    return sp.cancel(1/v)
def R(m):  # levels: A_k = 1+u-(u+t x^(2k+1))/B_k, B_k = 1 - t x^(2k+2)/A_{k+1}; m = number of (A,B) pairs
    v=sp.Integer(1)  # tail A_m = 1 ?
    for k in range(m-1,-1,-1):
        B=1-t*x**(2*k+2)/v
        v=1+u-(u+t*x**(2*k+1))/B
    return sp.cancel(1/v)
for n in range(1,5):
    for m in range(1,4):
        d=sp.cancel(L(n)-R(m))
        num=sp.numer(d)
        # x-adic valuation of numerator
        p=sp.Poly(sp.expand(num),x)
        mons=[mm[0] for mm in p.monoms()]
        print(n,m,'val',min(mons) if mons else 'inf')
