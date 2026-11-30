# experiments for A207569 / A215066 identity in Q[[x]], q = 1+x
import sys
sys.path.insert(0, sys.path[0])
import ps
from ps import *
from math import comb
from fractions import Fraction
K = int(sys.argv[1]) if len(sys.argv) > 1 else 40
ps.setN(K)
O = one()
def qp(k):
    if k >= 0: return [comb(k, i) if i <= k else 0 for i in range(K)]
    r = one()
    for _ in range(-k): r = div_1m(r, -1, 1)
    return r
def qpoch(a_exp_sign, ):
    pass
# U_n = (q;q^2)_n, W_n = (-q^2;q^2)_n
U = [one()]; W = [one()]
for n in range(1, 2*K+4):
    U.append(mul(U[-1], sub(O, qp(2*n-1))))
    W.append(mul(W[-1], add(O, qp(2*n))))
G = [0]*K
for n in range(len(U)): G = add(G, scal((-1)**n, U[n]))
# RF-transferred form
G2 = [0]*K
for n in range(K+2):
    tt = mul(mul(U[n], add(qp(3*n*n), qp(3*n*n+4*n+1))), inv(W[n]))
    G2 = add(G2, scal((-1)**n, tt))
G2 = [Fraction(v, 2) for v in G2]
# RHS rewritten
R = [0]*K
for m in range(K+2):
    R = add(R, scal((-1)**m, mul(qp(-(m+1)*(2*m+1)), mul(U[m], W[m]))))
print('G==G2', G == G2, ' G==R', G == R)
print('G', G[:12])
