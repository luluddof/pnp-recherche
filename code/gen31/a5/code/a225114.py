# A225114 / A006958: S-fraction 1/(1-q/(1-q/(1-q^2/(1-q^2/...)))) vs compositions, and the T^(j)_k relations
import sys, json
sys.path.insert(0, sys.path[0])
import ps
from ps import *
N = int(sys.argv[1]); D = sys.argv[2]
ps.setN(N)
def data(a):
    d = json.load(open(f'{D}/{a}/entry.json'))
    return [int(x) for x in d[0]['data'].split(',')]
O = one()
# compositions DP: f[n][c] = sum over compositions of n ending with part c of prod min ; g similarly with prod (min+1)
def comp_sum(plus):
    f = [[0]*(N) for _ in range(N)]
    tot = [0]*N; tot[0] = 1
    for n in range(1, N):
        for c in range(1, n+1):
            if c == n: f[n][c] = 1
            else:
                s = 0
                for b in range(1, n-c+1):
                    if f[n-c][b]: s += f[n-c][b]*(min(b, c)+plus)
                f[n][c] = s
        tot[n] = sum(f[n])
    return tot
H = comp_sum(0); G = comp_sum(1)
# S-fraction, depth enough
K = one()
for j in range(2*N, 0, -1):
    lam = mono(1, (j+1)//2)
    K = inv(sub(O, mul(lam, K)))
print('A006958: K-1 == H', sub(K, O) == [0]+H[1:], H[1:25] == data('A006958')[:24])
Kur = inv(sub(scal(2, O), K))
print('A225114 Kurkov: ', Kur == G, G[:25] == data('A225114')[:25])
# T^(j)_k relations
def qp(n):
    r = one()
    for i in range(1, n+1): r = mul_1m(r, 1, i)
    return r
def T(j, k):
    s = [0]*N
    for m in range(N):
        e = m*(m+1)//2 + k*m
        if e >= N: break
        s = add(s, scal((-1)**m, mul(mono(1, e), inv(mul(qp(m), qp(m+j))))))
    return s
ok = True
for j in range(0, 4):
    for k in range(1, 5):
        if sub(T(j, k), T(j, k-1)) != mul(mono(1, k), T(j+1, k)): ok = False
        if sub(T(j+1, k), T(j, k)) != mul(mono(1, j+1), T(j+1, k+1)): ok = False
print('relations (A),(B):', ok)
print('K == T0_1/T0_0:', K == mul(T(0, 1), inv(T(0, 0))))
