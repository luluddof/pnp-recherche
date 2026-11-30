# exact verification, batch 2
import sys, json
sys.path.insert(0, sys.path[0])
import ps
from ps import *
from math import comb

M = int(sys.argv[1]); D = sys.argv[2]
ps.setN(M); N = M
res = {}
def data(a):
    d = json.load(open(f'{D}/{a}/entry.json'))
    if isinstance(d, dict): d = d.get('results', d)
    return [int(x) for x in d[0]['data'].split(',')]

# --- A138155 (bivariate): check coefficient of t^k: x^k prod_{j=1..k} 1/(1-(x+..+x^j)) vs proven g.f. column k
# proven: Sum_{n>=0} (-1)^n t z^{2n+1}(1-z)/prod_{i=1..n+1}((1-z)(1-t z^i)-z)  -> expand as polynomial in t via sympy (small N)
NN = 40
# bivariate: list over z-degree of dict t-degree -> coeff
def bmul(A, B):
    R = [dict() for _ in range(NN)]
    for i in range(NN):
        if not A[i]: continue
        for j in range(NN-i):
            for ta, ca in A[i].items():
                for tb, cb in B[j].items():
                    R[i+j][ta+tb] = R[i+j].get(ta+tb, 0) + ca*cb
    return R
def binv(A):  # A[0] == {0:1}
    R = [dict() for _ in range(NN)]; R[0] = {0: 1}
    for n in range(1, NN):
        acc = {}
        for k in range(1, n+1):
            if not A[k]: continue
            for ta, ca in A[k].items():
                for tb, cb in R[n-k].items():
                    acc[ta+tb] = acc.get(ta+tb, 0) - ca*cb
        R[n] = {k: v for k, v in acc.items() if v}
    return R
tot = [dict() for _ in range(NN)]
den = [dict() for _ in range(NN)]; den[0] = {0: 1}
for n in range(0, NN//2+1):
    i = n+1
    fac = [dict() for _ in range(NN)]; fac[0] = {0: 1}; fac[1] = {0: -2}
    if i < NN: fac[i][1] = fac[i].get(1, 0) - 1
    if i+1 < NN: fac[i+1][1] = fac[i+1].get(1, 0) + 1
    den = bmul(den, fac)
    num = [dict() for _ in range(NN)]
    if 2*n+1 < NN: num[2*n+1] = {1: (-1)**n}
    if 2*n+2 < NN: num[2*n+2] = {1: -(-1)**n}
    tt = bmul(num, binv(den))
    for e in range(NN):
        for k, v in tt[e].items(): tot[e][k] = tot[e].get(k, 0) + v
ok = True
ps.setN(NN)
for k in range(1, NN):
    cc = mono(1, k)
    for j in range(1, k+1):
        cc = mul(cc, inv(poly({0: 1, **{i: -1 for i in range(1, j+1)}})))
    for e in range(NN):
        if tot[e].get(k, 0) != cc[e]: ok = False
res['A138155'] = ok; print('A138155', ok, flush=True)
ps.setN(M)

# --- A097042: 1 + 2 Sum q^(n(n+1)/2)/((1+q^n)(q;q)_n) vs 1 + 2*L ; L = distinct partitions least part odd (direct DP)
L = [0]*N
# distinct partitions with least part odd: Sum_{k>=1} x^(2k-1) prod_{j>=2k}(1+x^j)
for k in range(1, N):
    if 2*k-1 >= N: break
    tt = mono(1, 2*k-1)
    for j in range(2*k, N): tt = add(tt, shift(tt, j))
    L = add(L, tt)
C = one()
for n in range(1, N):
    e = n*(n+1)//2
    if e >= N: break
    tt = mono(1, e)
    for k in range(1, n+1): tt = div_1m(tt, 1, k)
    tt = div_1m(tt, -1, n)
    C = add(C, scal(2, tt))
dd = data('A097042')
res['A097042'] = (C[1:] == scal(2, L[1:]), C[:len(dd)] == dd[:N])

# --- A376628
A = [0]*N
for k in range(0, N):
    e = k*(k+1)
    if e >= N: break
    tt = mono(1, e)
    for j in range(1, k+1): tt = div_1m(tt, 1, 2*j-1)
    A = add(A, tt)
nu_m = [0]*N  # nu(-q) = Sum q^(n(n+1))/(q;q^2)_{n+1}
for n in range(0, N):
    e = n*(n+1)
    if e >= N: break
    tt = mono(1, e)
    for j in range(0, n+1): tt = div_1m(tt, 1, 2*j+1)
    nu_m = add(nu_m, tt)
c1 = div_1m(add(one(), shift(nu_m, 1)), -1, 1)
c2 = one(); pr = one()
for k in range(0, N):
    if k > 0: pr = add(pr, shift(pr, 2*k+1))
    if k+2 >= N: break
    c2 = add(c2, shift(pr, k+2))
nu2 = [0]*N; pr = one()  # Sum q^n (-q;q^2)_n
for n in range(0, N):
    if n > 0: pr = add(pr, shift(pr, 2*n-1))
    nu2 = add(nu2, shift(pr, n))
dd = data('A376628')
res['A376628'] = (c1 == A, c2 == A, nu2 == nu_m, A[:len(dd)] == dd[:N])

# --- A118302
a118 = [0]*N; pr = one()
for Lg in range(1, N):
    if Lg >= 2: pr = add(pr, shift(pr, Lg-1))
    tt = shift(pr, Lg)
    for n in range(N):
        if n % 2 != Lg % 2: a118[n] += tt[n]
Sp = [0]*N; tt = one()
for n in range(1, 2*(N//2+3)+1):
    if 2*n-1 < N: tt = div_1m(tt, 1, 2*n-1)
    Sp = add(Sp, scal((-1)**n, tt))
dd = data('A118302')
res['A118302'] = (Sp[1:] == a118[1:], a118[1:len(dd)+1] == dd)

# --- A203568: Sum_{n>=1} (-1)^(n+1) x^(2n-1)/(-x;x^2)_n
f = [0]*N
for k in range(1, N):
    for e, s in ((k*(3*k-1)//2, 1), (k*(3*k+1)//2, -1)):
        if e < N: f[e] += s
B = [0]*N; tt = one()
for n in range(1, N):
    if 2*n-1 >= N: break
    tt = div_1m(tt, -1, 2*n-1)
    B = add(B, scal((-1)**(n+1), shift(tt, 2*n-1)))
dd = data('A203568')
res['A203568'] = (B == f, f[:len(dd)] == dd[:N])

# ---------- (1+x)-type, x-adic. K terms ----------
K = min(N, 90); ps.setN(K)
def qp(k):  # (1+x)^k
    if k >= 0:
        return [comb(k, i) if i <= k else 0 for i in range(K)]
    r = one()
    for _ in range(-k): r = div_1m(r, -1, 1)
    return r
def qpm(k):  # (1-x)^k
    r = qp(k); return [c*(-1)**i for i, c in enumerate(r)]
O = one()
def seriesloop(termfun, start=0):
    s = [0]*K; n = start
    while True:
        tt = termfun(n)
        if tt is None: break
        s = add(s, tt); n += 1
        if n > 4*K+10: break
    return s
# A138265: Sum_n prod_{i<=n}(1 - (1+x)^(-i)) vs 1 + Sum n (1+x)^(-(n+1)) prod(...)
P = [one()]
for n in range(1, 2*K+5): P.append(mul(P[-1], sub(O, qp(-n))))
g138 = [0]*K
for n in range(0, 2*K+5): g138 = add(g138, P[n])
c138 = one()
for n in range(0, 2*K+4): c138 = add(c138, scal(n, mul(qp(-(n+1)), P[n])))
dd = data('A138265')
res['A138265'] = (c138 == g138, g138[:len(dd)] == dd[:K])
# A179525: A = Sum prod ((1+x)^k - 1)
Q = [one()]
for n in range(1, 2*K+5): Q.append(mul(Q[-1], sub(qp(n), O)))
A179 = [0]*K
for n in range(2*K+5): A179 = add(A179, Q[n])
ca = [0]*K; pr = one()
for n in range(0, 2*K+5):
    if n > 0: pr = mul(pr, sub(O, qp(-2*n)))
    ca = add(ca, mul(qp(-(n+1)), pr))
cb = [0]*K; pr = one()
for n in range(0, K+5):
    if n > 0: pr = mul(mul(pr, sub(O, qp(2*n-1))), sub(O, qp(2*n)))
    cb = add(cb, mul(qp(2*n+1), pr))
dd = data('A179525')
res['A179525'] = (ca == A179, cb == A179, A179[:len(dd)] == dd[:K])
# A289313: substitute 1-x -> (1-x)/(1+x)
def r_pow(k):  # ((1-x)/(1+x))^k
    return mul(qpm(k), qp(-k))
F289 = [0]*K; pr = one()
for n in range(0, 2*K+5):
    if n > 0: pr = mul(pr, sub(r_pow(-n), O))
    F289 = add(F289, pr)
c289 = [0]*K; pr = one()
for n in range(0, K+5):
    if n > 0: pr = mul(mul(pr, sub(r_pow(2*n-1), O)), sub(r_pow(2*n), O))
    c289 = add(c289, mul(r_pow(-(n+1)*(2*n+1)), pr))
dd = data('A289313')
res['A289313'] = (c289 == F289, F289[:len(dd)] == dd[:K])
# A207569: Sum prod ((1+x)^(2k-1) - 1)
G = [0]*K; pr = one()
for n in range(0, 2*K+5):
    if n > 0: pr = mul(pr, sub(qp(2*n-1), O))
    G = add(G, pr)
ca = [0]*K; pr = one()
for n in range(0, 4*K+5):
    if n > 0: pr = mul(pr, add(O, scal((-1)**n, qp(-n))))
    ca = add(ca, scal((-1)**n, pr))
cb = [0]*K; pr = one()
for n in range(0, 4*K+5):
    if n > 0:
        fct = add(O, scal((-1)**n, qp(n)))
        pr = mul(pr, mul(fct, fct))
    cb = add(cb, scal((-1)**n, mul(qp(n+1), pr)))
cc = [0]*K; pr = one()
for n in range(0, 4*K+5):
    if n > 0: pr = mul(pr, add(O, scal((-1)**n, qp(-n))))
    cc = add(cc, mul(qp(-(n+1)), pr))
from fractions import Fraction
cc = [Fraction(v, 2) for v in add(O, cc)]
dd = data('A207569')
res['A207569'] = (ca == G, cb == G, cc == G, G[:len(dd)] == dd[:K])

for k, v in res.items(): print(k, v)
print('N', N, 'K', K)
