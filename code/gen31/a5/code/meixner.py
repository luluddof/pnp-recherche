# S-fractions for e.g.f. e^{g s t} (A - (A-1) e^{s t})^{-b}: family I (g=0) and II (g=b)
import sys, json
sys.path.insert(0, sys.path[0])
import ps
from ps import *
from fractions import Fraction as Fr
from math import factorial
N = 30; ps.setN(N)
D = sys.argv[1]
def data(a):
    return [int(x) for x in json.load(open(f'{D}/{a}/entry.json'))[0]['data'].split(',')]
def egf_moments(A, b, g, s):
    # coefficients n! [t^n] exp(g s t) * (A - (A-1) exp(s t))^(-b)
    # log of (A - (A-1)e^{st}) = log(1 - (A-1)(e^{st}-1))
    E = [Fr(s**n, factorial(n)) for n in range(N)]; E[0] = Fr(0)  # e^{st}-1
    u = [-(A-1)*v for v in E]  # so inner = 1 + u
    # log(1+u)
    L = [Fr(0)]*N; p = [Fr(1)] + [Fr(0)]*(N-1)
    for k in range(1, N):
        p = mul(p, u)
        L = [l + Fr((-1)**(k+1), k)*v for l, v in zip(L, p)]
    L = [-b*v for v in L]
    L[1] += g*s
    # exp(L)
    dL = [L[i+1]*(i+1) for i in range(N-1)]
    Ex = [Fr(0)]*N; Ex[0] = Fr(1)
    for n in range(1, N):
        Ex[n] = sum(dL[k]*Ex[n-1-k] for k in range(n))/n
    # times A^{-b}: only if b integer/rational -> handle normalisation: (A - (A-1)e^{st}) at t=0 equals 1, fine
    return [Ex[n]*factorial(n) for n in range(N)]
def sfrac(alpha):
    K = one()
    for j in range(len(alpha), 0, -1):
        K = inv(sub(one(), mul(mono(alpha[j-1], 1), K)))
    return K
def alphas(A, b, fam, s, M=2*N+2):
    out = []
    for i in range(1, M+1):
        k = (i+1)//2
        if fam == 'I': out.append(s*((A-1)*(b+k-1) if i % 2 else A*k))
        else: out.append(s*(A*(b+k-1) if i % 2 else (A-1)*k))
    return out
cases = [  # entry, A, b, family, scale, first alphas as printed by Bala
 ('A354242', 5, Fr(1,2), 'I', 1, [2,5,6,10,10,15]),
 ('A354253', 9, Fr(1,2), 'I', 1, [4,9,12,18,20,27]),
 ('A352117', 2, Fr(1,2), 'I', 2, [1,4,3,8]),
 ('A276371', 2, Fr(1,4), 'II', 2, [1,2,5,4,9,6,13,8]),
 ('A365777', 2, Fr(3,4), 'II', 2, [3,2,7,4,11,6,15,8,19]),
 ('A365782', 3, Fr(1,4), 'I', 2, [1,6,5,12,9,18,13,24]),
 ('A365794', 3, Fr(3,4), 'I', 2, [3,6,7,12,11,18,15,24]),
 ('A346982', 4, Fr(1,3), 'I', 1, [1,4,4,8,7,12]),
 ('A346983', 5, Fr(1,4), 'I', 1, [1,5,5,10,9,15]),
 ('A346984', 6, Fr(1,5), 'I', 1, [1,6,6,12,11,18]),
 ('A346985', 7, Fr(1,6), 'I', 1, [1,7,7,14,13,21]),
 ('A365555', 7, Fr(1,3), 'I', 1, [2,7,8,14,14,21]),
 ('A365556', 7, Fr(2,3), 'I', 1, [4,7,10,14,16,21]),
 ('A365557', 7, Fr(5,6), 'I', 1, [5,7,11,14,17,21]),
 ('A004123', 3, Fr(1), 'I', 1, [2,3,4,6]),
 ('A305404', 3, Fr(1,2), 'I', 1, [1,3,3,6,5,9,7]),
 ('A162314', 2, Fr(1), 'II', 2, [4,2,8,4]),
]
for a, A, b, fam, s, printed in cases:
    g = 0 if fam == 'I' else b
    m = egf_moments(A, b, g, s)
    al = alphas(A, b, fam, s)
    K = sfrac(al)
    d = data(a)
    off = 0
    # align data (offset may be 0 or 1 with leading 1)
    ok_data = (m[:min(len(d), N)] == d[:N]) or (m[1:min(len(d), N)+1] == d[:N-1])
    print(a, 'CF==moments', K == m, ' moments==data', ok_data, ' alphas match printed', al[:len(printed)] == printed, al[:8])
