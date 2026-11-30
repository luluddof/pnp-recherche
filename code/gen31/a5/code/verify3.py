# batch 3: A097042 definition, A053254 conj, A163945, A171814, A215066
import sys, json
sys.path.insert(0, sys.path[0])
import ps
from ps import *
from math import comb, factorial
from fractions import Fraction
import sympy as sp
M = int(sys.argv[1]); D = sys.argv[2]
ps.setN(M); N = M
def data(a):
    d = json.load(open(f'{D}/{a}/entry.json'))
    if isinstance(d, dict): d = d.get('results', d)
    return [int(x) for x in d[0]['data'].split(',')]
# A097042 definition (1+4J)/theta, theta = 1+2 Sum (-1)^m q^(m^2)
J = [0]*N
for n in range(1, N):
    e = (3*n*n+n)//2
    if e >= N: break
    J = add(J, scal((-1)**n, div_1m(mono(1, e), -1, n)))
th = one()
for m in range(1, N):
    if m*m >= N: break
    th[m*m] += 2*(-1)**m
G = mul(add(one(), scal(4, J)), inv(th))
L = [0]*N
for k in range(1, N):
    if 2*k-1 >= N: break
    tt = mono(1, 2*k-1)
    for j in range(2*k, N): tt = add(tt, shift(tt, j))
    L = add(L, tt)
print('A097042 def == 1+2L:', G == add(one(), scal(2, L)))
# A053254: a(n) = (-1)^n (A376628(n) + A376628(n+1))
A = [0]*N
for k in range(0, N):
    e = k*(k+1)
    if e >= N: break
    tt = mono(1, e)
    for j in range(1, k+1): tt = div_1m(tt, 1, 2*j-1)
    A = add(A, tt)
nu = [0]*N
for n in range(0, N):
    e = n*(n+1)
    if e >= N: break
    tt = mono(1, e)
    for j in range(0, n+1): tt = div_1m(tt, -1, 2*j+1)
    nu = add(nu, tt)
print('A053254 conj:', all(nu[n] == (-1)**n*(A[n]+A[n+1]) for n in range(N-1)), nu[:12] == data('A053254')[:12])
# A163945 / A171814: compare bivariate g.f. with formula, 30 rows
x, t = sp.symbols('x t')
R = 25
g = sp.sqrt(1+t)/(1+(1-4*x)*t)**sp.Rational(3, 2)
s = sp.expand(sp.series(g, t, 0, R).removeO())
def swing(n): return factorial(n)//factorial(n//2)**2
ok = True
for n in range(R):
    row = sp.Poly(s.coeff(t, n), x)
    for k in range(n+1):
        if row.coeff_monomial(x**k) != (-1)**(n-k)*comb(n, k)*swing(2*k+1): ok = False
print('A163945:', ok)
R = 22
def binser(c, alpha):  # (1 - c t)^alpha as list of sympy exprs in x, length R+1
    out = []; coef = sp.Integer(1)
    for n in range(R+1):
        out.append(sp.expand(coef*(-c)**n)); coef = coef*(alpha-n)/(n+1)
    return out
def smul(A, B): return [sp.expand(sum(A[i]*B[n-i] for i in range(n+1))) for n in range(R+1)]
h = smul(smul([1, -x] + [0]*(R-1), binser(x, sp.Rational(-1, 2))), binser(4+x, sp.Rational(-1, 2)))
ok = True
for n in range(R-1):
    row = sp.expand(h[n+1]/2)  # (h - 1)/(2t): coefficient t^n
    for k in range(n+1):
        if row.coeff(x, k) != comb(n, k)*comb(2*(n-k)+1, n-k+1): ok = False
print('A171814:', ok)
# A215066: e.g.f. Sum prod (exp((2k-1)t)-1) vs Bala Sum (-1)^n prod (1+(-1)^k exp(-k t)), exact via rationals in t
K = 22
tt_ = sp.symbols('tt')
def ser(e): return sp.Poly(sp.series(e, tt_, 0, K).removeO(), tt_)
# work with truncated exponentials as Fraction lists
def expser(c):  # exp(c t) truncated
    return [Fraction(c**i, factorial(i)) for i in range(K)]
ps.setN(K)
O = one()
G = [0]*K; pr = one()
for n in range(0, K+2):
    if n > 0: pr = mul(pr, sub(expser(2*n-1), O))
    G = add(G, pr)
B = [0]*K; pr = one()
for n in range(0, 4*K+4):
    if n > 0: pr = mul(pr, add(O, scal((-1)**n, expser(-n))))
    B = add(B, scal((-1)**n, pr))
egf = [G[i]*factorial(i) for i in range(K)]
print('A215066:', G == B, egf[:12] == data('A215066')[:12], egf[:8])
