# batch 4: trivial ones found in the wider search
import sys, json
sys.path.insert(0, sys.path[0])
import ps
from ps import *
from math import comb, factorial, isqrt
from fractions import Fraction
from sympy import divisors
M = int(sys.argv[1]); D = sys.argv[2]
ps.setN(M); N = M
def data(a):
    d = json.load(open(f'{D}/{a}/entry.json'))
    if isinstance(d, dict): d = d.get('results', d)
    return [int(x) for x in d[0]['data'].split(',')]
O = one()
def sqrt_series(a):  # a[0] == 1, Fraction-free if possible
    r = [Fraction(0)]*N; r[0] = Fraction(1)
    for n in range(1, N):
        s = a[n] - sum(r[k]*r[n-k] for k in range(1, n))
        r[n] = Fraction(s, 2)
    return r
# --- A022493: Fishburn: Sum (q;q)_n, q = 1-x
K = min(N, 60); ps.setN(K); O = one()
def qp(k):  # (1-x)^k
    if k >= 0: return [comb(k, i)*(-1)**i if i <= k else 0 for i in range(K)]
    r = one()
    for _ in range(-k): r = div_1m(r, 1, 1)
    return r
u = [one()]
for n in range(1, K+3): u.append(mul(u[-1], sub(O, qp(n))))
F = [0]*K
for n in range(K+3): F = add(F, u[n])
c1 = [0]*K; c2 = O[:]
for n in range(1, K+3):
    c1 = add(c1, scal(n, mul(qp(n), u[n-1])))
    c2 = sub(c2, scal(n, mul(qp(2*n+1), u[n-1])))
xF = shift(F, 1)
print('A022493', c1 == F, c2 == xF, F[:20] == data('A022493')[:20])
# --- A194530 (only (1)<=>(2)) and its definition via W(y,z): compute [y^n z^2] W by the functional equation numerically
q = [Fraction(1)]
# q = 1/(1+x)
qq = div_1m(one(), -1, 1)
def qpow(k):
    r = one()
    for _ in range(k): r = mul(r, qq)
    return r
uu = [one()]
for n in range(1, K+3): uu.append(mul(uu[-1], sub(O, qpow(n))))
A1 = [0]*K; A2 = [0]*K
for n in range(K+3):
    A1 = add(A1, scal(n, uu[n]))
    A2 = add(A2, scal(n*(n+1), mul(qpow(n+1), uu[n])))
A2 = [Fraction(v, 2) for v in A2]
print('A194530 (1)==(2):', A1 == A2, ' (1)==data:', A1[:20] == data('A194530')[:20])
ps.setN(N); O = one()
# --- A390208 / A389343
P = one()
for j in range(1, N): P = div_1m(P, 1, j)
P3 = mul(mul(P, P), P)
Px3 = [P[n//3] if n % 3 == 0 else 0 for n in range(N)]
print('A390208', [Fraction(a-b, 3) for a, b in zip(P3, Px3)][:30] == data('A390208')[:30],
      'A389343', [Fraction(a+2*b, 3) for a, b in zip(P3, Px3)][:30] == data('A389343')[:30])
# brute force definition for small n: colored partitions with color-sum mod 3
def colored(nmax):
    # g.f. in x with weights z^color mod 3: product over parts j, colors c of 1/(1 - z^c x^j)
    tab = [[0]*3 for _ in range(nmax+1)]; tab[0][0] = 1
    for j in range(1, nmax+1):
        for c in range(3):
            for n in range(j, nmax+1):
                for r in range(3):
                    tab[n][(r+c) % 3] += tab[n-j][r]
    return tab
tb = colored(40)
print('  brute:', [tb[n][1] for n in range(30)] == data('A390208')[:30], [tb[n][0] for n in range(30)] == data('A389343')[:30])
# --- A129509: defining g.f. (1+x+x^2-sqrt(D))/2 vs Bala exp formula: x^3 exp(Sum g(n,x)(-x)^n/n)
Dp = poly({0: 1, 1: 2, 2: 3, 3: -2, 4: 1})
sD = sqrt_series(Dp)
G = [Fraction(a, 1) for a in poly({0: 1, 1: 1, 2: 1})]
G = [(a - b)/2 for a, b in zip(G, sD)]
# Bala: log series L = Sum_n g(n,x) (-x)^n / n ; exp via ODE
L = [Fraction(0)]*N
for n in range(1, N):
    for k in range(n+1):
        e = n + k
        if e < N: L[e] += Fraction(comb(n, k)**2*(-1)**n, n)
def exp_series(L):
    # E' = L' E
    E = [Fraction(0)]*N; E[0] = Fraction(1)
    dL = [L[i+1]*(i+1) for i in range(N-1)]
    for n in range(1, N):
        E[n] = sum(dL[k]*E[n-1-k] for k in range(n))/n
    return E
E = exp_series(L)
B = shift(E, 3)
print('A129509 Bala:', B == G, G[:15] == data('A129509')[:15])
# Arndt CF: q^2 (1 - 1/G), G = 1 + q/(1 + q^2/G) iterated
Gc = one()
for it in range(N):
    inner = add(O, mul(poly({2: 1}), inv(Gc)))
    Gc = add(O, mul(poly({1: 1}), inv(inner)))
Ar = mul(poly({2: 1}), sub(O, inv(Gc)))
print('A129509 Arndt CF:', Ar == G)
# --- A167638
Dp = poly({0: 1, 2: -4, 3: -2, 6: 1}); sD = sqrt_series(Dp)
num = [Fraction(a) for a in poly({0: 1, 1: 2, 3: -1})]
num = [a - b for a, b in zip(num, sD)]  # (1+2z-z^3-sqrt)/(2z(1+z))
num = num[1:] + [Fraction(0)]
G = [v/2 for v in div_1m(num, -1, 1)]
L = [Fraction(0)]*N
for n in range(1, N):
    # g(n,1+x) x^(2n) = Sum_k C(n,k)^2 (1+x)^k x^(2n)
    for k in range(n+1):
        for i in range(k+1):
            e = 2*n + i
            if e < N: L[e] += Fraction(comb(n, k)**2*comb(k, i), n)
E = exp_series(L)
B = add(one(), shift(E, 3))
print('A167638 Bala:', B[:N-2] == G[:N-2], G[:20] == data('A167638')[:20])
# --- A371798: conj vs definition
a = [sum((-1)**k*comb(2*n-2*k-1, n-2*k) if 2*n-2*k-1 >= 0 else (1 if n-2*k == 0 else 0) for k in range(n//2+1)) for n in range(N)]
s = sqrt_series(poly({0: 1, 1: -4}))
den = [Fraction(v) for v in poly({0: 2, 1: -11, 2: 14, 3: -8})]
den = add(den, mul([Fraction(v) for v in poly({0: 2, 1: -3})], s))
# den[0] = 4
inv0 = Fraction(1, den[0]); dn = [v*inv0 for v in den]
r = [Fraction(0)]*N; r[0] = Fraction(1)
for n in range(1, N): r[n] = -sum(dn[k]*r[n-k] for k in range(1, n+1))
r = [v*inv0 for v in r]
C = add(one(), mul([Fraction(v) for v in poly({1: 4, 2: -10, 3: 8})], r))
print('A371798:', C == a, a[:15] == data('A371798')[:15])
# --- A038991 / A066108
a38 = [0]*N
for k in range(1, N):
    for l in range(1, N):
        if k*l >= N: break
        for m in range(1, N):
            e = k*l*m
            if e >= N: break
            for j in range(1, N):
                if e*j >= N: break
                a38[e*j] += k*l*l*m**3
def a38def(n):
    s = 0
    for d1 in divisors(n):
        for d2 in divisors(n//d1):
            for d3 in divisors(n//d1//d2):
                s += d2*d3**2*(n//d1//d2//d3)**3
    return s
print('A038991:', all(a38[n] == a38def(n) for n in range(1, N)), a38[1:20] == data('A038991')[:19])
