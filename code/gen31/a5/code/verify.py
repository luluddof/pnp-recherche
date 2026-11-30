# exact numerical verification of Bala's conjectured g.f.s (and intermediate lemmas)
import sys, json
sys.path.insert(0, sys.path[0])
import ps
from ps import *
from sympy import divisor_sigma, divisors

M = int(sys.argv[1]) if len(sys.argv) > 1 else 300
ps.setN(M)
N = M
res = {}

def data(a):
    d = json.load(open(f'{sys.argv[2]}/{a}/entry.json'))
    if isinstance(d, dict): d = d.get('results', d)
    return [int(x) for x in d[0]['data'].split(',')]

# ---------- A048285 ----------
# definition side: DP over Dyck paths with nondecreasing peaks: state (height, last peak, direction)
def dyck_nondec(nmax):
    # count by semilength via DP on steps: states (h, lastpeak, prev step up?)
    from collections import defaultdict
    out = [0]*(nmax+1); out[0] = 1
    cur = defaultdict(int); cur[(0, 0, 0)] = 1  # (h, lastpeak, prevUp)
    for step in range(1, 2*nmax+1):
        nxt = defaultdict(int)
        for (h, lp, pu), c in cur.items():
            # up
            if h+1 <= 2*nmax-step+1:
                nxt[(h+1, lp, 1)] += c
            # down: if prev was up, a peak at h
            if h > 0:
                if pu:
                    if h < lp: continue
                    nxt[(h-1, h, 0)] += c
                else:
                    nxt[(h-1, lp, 0)] += c
        cur = nxt
        if step % 2 == 0:
            out[step//2] = sum(c for (h, lp, pu), c in cur.items() if h == 0)
    return out
d = dyck_nondec(60)
G = one()
term = one()
for n in range(0, N):
    if n > 0:
        # term *= x(1-x)/(1-2x+x^(n+1))
        term = shift(mul_1m(term, 1, 1), 1)
        term = mul(term, inv(poly({0: 1, 1: -2, n+1: 1})))
    if n > 0: G = add(G, term)
    if not any(term): break
# proven g.f. in entry
P = one(); den = one()
for n in range(0, N):
    den = mul(den, add(poly({0: 1, 1: -2}), poly({n+1: -1, n+2: 1})))
    t = mul(shift(mul_1m(one(), 1, 1), 2*n+1), inv(den))
    t = scal((-1)**n, t)
    if 2*n+1 >= N: break
    P = add(P, t)
res['A048285'] = (G[:61] == d, G == P, G[:30] == data('A048285')[:30])

# ---------- A143062 / A118301 ----------
f = [0]*N
for k in range(0, N):
    for e, s in ((k*(3*k+1)//2, 1), (k*(3*k-1)//2, -1)):
        if k == 0 and s == -1: continue
        if e < N: f[e] += s
# Bala conj #1 for A143062 (n>=1): 1 + Sum_{n>=1} (-1)^n x^(2n-1)/prod_{k<=n}(1+x^(2k-1))
B = one(); den = one()
for n in range(1, N):
    den = mul(den, poly({0: 1, 2*n-1: 1}))  # not efficient but fine
    if 2*n-1 >= N: break
    B = add(B, scal((-1)**n, mul(mono(1, 2*n-1), inv(den))))
# Bala conj #2 for A143062: (1/(1+x))*(2 - Sum_{n>=0} (-1)^n x^(3n)/prod_{k<=n}(1+x^(2k)))
S = [0]*N; den = one()
for n in range(0, N):
    if n > 0: den = mul(den, poly({0: 1, 2*n: 1}))
    if 3*n >= N: break
    S = add(S, scal((-1)**n, mul(mono(1, 3*n), inv(den))))
C2 = mul(sub(scal(2, one()), S), inv(poly({0: 1, 1: 1})))
# Arndt form: Sum_n (-q)^n prod_{k<n}(1+q^k)
Ar = [0]*N; pr = one()
for n in range(0, N):
    if n >= 2: pr = mul(pr, poly({0: 1, n-1: 1}))
    Ar = add(Ar, scal((-1)**n, shift(pr, n)))
# lemma: Sum_m q^(m(m-1)/2)/(-q;q)_m = 2 ; Sum_m (-1)^m ... = 2-2F
L1 = [0]*N; L2 = [0]*N; den = one()
for m in range(0, N):
    if m > 0: den = mul(den, poly({0: 1, m: 1}))
    if m*(m-1)//2 >= N: break
    t = shift(inv(den), m*(m-1)//2)
    L1 = add(L1, t); L2 = add(L2, scal((-1)**m, t))
res['A143062'] = (B == f, C2 == f, Ar == f, L1 == scal(2, one()), L2 == sub(scal(2, one()), scal(2, f)), f[:len(data('A143062'))] == data('A143062')[:N])
# A118301 definition: distinct partitions with largest part = n mod 2
# dp[L] = gf of distinct partitions with largest part exactly L = x^L (-x;x)_{L-1}
a118 = [0]*N; pr = one()
for L in range(1, N):
    if L >= 2: pr = mul(pr, poly({0: 1, L-1: 1}))
    t = shift(pr, L)
    for n in range(N):
        if n % 2 == L % 2: a118[n] += t[n]
# Bala: lim partial sums S_{2N+1} of Sum (-1)^(n+1)/prod_{k<=n}(1-x^(2k-1))
Sp = [0]*N; t = one()
for n in range(0, 2*(N//2+3)):
    if n > 0 and 2*n-1 < N: t = div_1m(t, 1, 2*n-1)
    Sp = add(Sp, scal((-1)**(n+1), t))
# x^(4m+1)/(x;x^2)_(2m+1) form
W = [0]*N
for m in range(0, N):
    if 4*m+1 >= N: break
    t = mono(1, 4*m+1)
    for k in range(1, 2*m+2): t = div_1m(t, 1, 2*k-1)
    W = add(W, t)
dat = data('A118301')
res['A118301'] = (Sp[1:] == a118[1:], W[1:] == a118[1:], a118[1:len(dat)+1] == dat, Sp[0])

# ---------- A053253 ----------
om = [0]*N
for n in range(0, N):
    e = 2*n*(n+1)
    if e >= N: break
    t = mono(1, e)
    for k in range(0, n+1):
        t = div_1m(div_1m(t, 1, 2*k+1), 1, 2*k+1)
    om = add(om, t)
c = one()
for n in range(0, N):
    if 3*n+1 >= N: break
    t = mono(1, 3*n+1)
    for k in range(0, n+1): t = div_1m(t, 1, 2*k+1)
    c = add(c, t)
c = div_1m(c, 1, 1)
res['A053253'] = (c == om, om[:50] == data('A053253')[:50])

# ---------- A113411 ----------
def chi8(d): return {1: 1, 3: 1, 5: -1, 7: -1}[d % 8]
a113 = [sum(chi8(d) for d in divisors(2*n+1)) for n in range(N)]
Ga = [0]*N
for n in range(N):
    sg = (-1)**(n*(n-1)//2)
    Ga = add(Ga, scal(sg, div_1m(mono(1, n), 1, 2*n+1)))
def bilateral(c0, c1, c2, c3):
    # Sum_{n in Z} (-1)^n x^(c0 n + c1)/(1 - x^(c2 n + c3))
    r = [0]*N
    for n in range(-N, N):
        e = c2*n+c3; ex = c0*n+c1
        if e > 0:
            if ex < N:
                t = [0]*N
                for m in range(0, N):
                    if ex+m*e >= N: break
                    if ex+m*e >= 0: t[ex+m*e] += 1
                    else: raise Exception('neg')
                r = add(r, scal((-1)**n, t))
        else:
            # 1/(1-x^{-E}) = -x^E/(1-x^E) = -Sum_{m>=1} x^{mE}
            E = -e
            for m in range(1, 10*N):
                ee = ex + m*E
                if ee >= N: break
                if ee < 0: raise Exception('neg exponent')
                r[ee] -= (-1)**n
    return r
Gb = bilateral(2, 0, 4, 1); Gc = bilateral(2, 1, 4, 3)
res['A113411'] = (Ga == a113, Gb == a113, Gc == a113, a113[:len(data('A113411'))] == data('A113411'))

# ---------- A033686 ----------
a336 = [int(divisor_sigma(3*n+2))//3 for n in range(N)]
def bilat2(c0, c1, c2, c3):
    # Sum_n x^(c0 n + c1)/(1 - x^(c2 n + c3))^2
    r = [0]*N
    for n in range(-N, N):
        e = c2*n+c3; ex = c0*n+c1
        if e > 0:
            for m in range(0, N):
                ee = ex+m*e
                if ee >= N: break
                if ee < 0: raise Exception('neg')
                r[ee] += m+1
        else:
            E = -e  # 1/(1-x^-E)^2 = x^{2E}/(1-x^E)^2 = Sum_{m>=0}(m+1)x^{E(m+2)}
            for m in range(0, 10*N):
                ee = ex + E*(m+2)
                if ee >= N: break
                if ee < 0: raise Exception('neg')
                r[ee] += m+1
    return r
res['A033686'] = (bilat2(1, 0, 3, 2) == a336, bilat2(5, 1, 3, 1) == a336, bilat2(2, 0, 3, 1) == a336, a336[:len(data('A033686'))] == data('A033686'))

# ---------- A292042 ----------
# (ix;x)_inf with Gaussian integers as pairs
re = one(); im = [0]*N
for k in range(1, N):
    # multiply by (1 - i x^k): (re + i im)(1 - i x^k) = re + im x^k + i(im - re x^k)
    sre = shift(re, k); sim = shift(im, k)
    re, im = add(re, sim), sub(im, sre)
Cj = [0]*N; den = one()
from fractions import Fraction
for n in range(0, N):
    if n > 0: den = mul_1m(den, 1, n)
    e = n*(n-1)//2
    if e >= N: break
    Cj = add(Cj, scal((-1)**e, shift(inv(den), e)))
res['A292042'] = ([Fraction(v, 2) for v in Cj] == re, re[:len(data('A292042'))] == data('A292042'))

# ---------- A158691 ----------
K = min(N, 120)
ps.setN(K)
def qpow(k):
    # (1-x)^k, k may be negative
    if k >= 0:
        r = one()
        for _ in range(k): r = mul_1m(r, 1, 1)
        return r
    r = one()
    for _ in range(-k): r = div_1m(r, 1, 1)
    return r
# Jelinek/Andrews: Sum_n prod_{i<=n} ((1-x)^(-i) - 1)
J = [0]*K; pr = one()
for n in range(0, K):
    if n > 0: pr = mul(pr, sub(qpow(-n), one()))
    J = add(J, pr)
Cc = [0]*K; pr = one()
for n in range(0, K):
    if n > 0:
        pr = mul(pr, sub(qpow(2*n-1), one())); pr = mul(pr, sub(qpow(2*n), one()))
    if not any(pr): break
    Cc = add(Cc, mul(qpow(-(n+1)*(2*n+1)), pr))
res['A158691'] = (Cc == J, J[:len(data('A158691'))] == data('A158691')[:K])

for k, v in res.items(): print(k, v)
print('N =', N, '(A158691 N =', K, ')')
