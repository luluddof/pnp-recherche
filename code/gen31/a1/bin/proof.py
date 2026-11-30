# Certificate (mod p + Hensel + dimension count) that for GENERAL 13 points Z in P^6,
#   dim ker( S^2 I_Z(2) -> S_4 ) >= 2   (=> IK conj fails at (7 vars, d=2, s=13); BW Conj 2.13 fails for nu_2(P^6)).
# Construction: M 5x5 skew matrix of linear forms on V=k^7, f = Pf(M) (5 quadrics), m1,m2 : V -> k^5 linear,
#   with M(u_t) m_a(u_t) = 0 (t=1..13, a=1,2).  Then g^a = M^T m_a are quadrics vanishing on Z, f vanish on Z
#   (rank M(u_t) <= 2), and kappa_a = sum_j f_j (.) g^a_j  lies in ker(S^2 I_Z(2) -> S_4)  (since m^T M Pf(M) = 0).
# Checks performed mod p at a point P=(M,m1,m2,Z) extracted from the numerical kernel:
#   (1) equations hold; (2) m1(u_t) ^ m2(u_t) != 0; (3) kappa_1, kappa_2 independent;
#   (4) Jacobian of the 130 equations wrt the 140 (M,m1,m2)-variables has rank 91 = 13*7 (each point block rank 7).
import sys, random, itertools
from flint import nmod_mat
p = int(sys.argv[2]) if len(sys.argv) > 2 else 2**31 - 1
seed = int(sys.argv[1]); n = 6; k = 13; nv = n + 1
rnd = random.Random(seed)
def mons(d):
    out = []
    for c in itertools.combinations_with_replacement(range(nv), d):
        e = [0]*nv
        for i in c: e[i] += 1
        out.append(tuple(e))
    return out
M1, M2, M3, M4 = mons(1), mons(2), mons(3), mons(4)
ix = {d: {m: i for i, m in enumerate(L)} for d, L in ((1, M1), (2, M2), (3, M3), (4, M4))}
def padd(a, b): return tuple(x+y for x, y in zip(a, b))
def pmul(P, Q):  # dict polys
    R = {}
    for a, ca in P.items():
        for b, cb in Q.items():
            m = padd(a, b); R[m] = (R.get(m, 0) + ca*cb) % p
    return {m: c for m, c in R.items() if c}
def plin(P, Q):
    R = dict(P)
    for m, c in Q.items(): R[m] = (R.get(m, 0) + c) % p
    return {m: c for m, c in R.items() if c}
def pscale(P, s): return {m: c*s % p for m, c in P.items() if c*s % p}
def peval(P, u):
    s = 0
    for m, c in P.items():
        v = c
        for x, e in zip(u, m): v = v*pow(x, e, p) % p
        s += v
    return s % p
def vec(P, d):
    v = [0]*len({1: M1, 2: M2, 3: M3, 4: M4}[d])
    for m, c in P.items(): v[ix[d][m]] = c
    return v
def frm(v, d): return {m: c % p for m, c in zip({1: M1, 2: M2, 3: M3, 4: M4}[d], v) if c % p}
def null(rows, ncols):
    if not rows: return [[1 if i == j else 0 for i in range(ncols)] for j in range(ncols)]
    K, kd = nmod_mat(rows, p).nullspace()
    return [[int(K[i, j]) for i in range(ncols)] for j in range(kd)]
def rank(rows): return nmod_mat(rows, p).rank() if rows else 0

U = [[rnd.randrange(1, p) for _ in range(nv)] for _ in range(k)]
# W = I_Z(2)
Wb = null([[peval({m: 1}, u) for m in M2] for u in U], len(M2)); w = len(Wb); assert w == 15
Wq = [frm(v, 2) for v in Wb]
# kernel of mu: S^2 W -> S_4
pairs = [(i, j) for i in range(w) for j in range(i, w)]
cols = [vec(pmul(Wq[i], Wq[j]), 4) for (i, j) in pairs]
Kmu = null([list(r) for r in zip(*cols)], len(pairs)); print('kernel of mu (mod p):', len(Kmu))
def symmat(v):
    A = [[0]*w for _ in range(w)]
    for c, (i, j) in enumerate(pairs):
        if i == j: A[i][i] = 2*v[c] % p
        else: A[i][j] = A[j][i] = v[c] % p
    return A
S = [symmat(v) for v in Kmu]
# F = common image of pencil members
kers = []
for t in (0, 1, 5, 77):
    At = [[(S[0][i][j] + t*S[1][i][j]) % p for j in range(w)] for i in range(w)]
    kers += null(At, w)
Fc = null(kers, w); print('dim F:', len(Fc))
Fq = []
for c in Fc:
    P_ = {}
    for ci, q in zip(c, Wq): P_ = plin(P_, pscale(q, ci))
    Fq.append(P_)
# linear syzygies: sum_j l_j f_j = 0
cols = []
for j, f in enumerate(Fq):
    for x in range(nv):
        cols.append(vec(pmul({M1[x]: 1}, f), 3))
Lsy = null([list(r) for r in zip(*cols)], 5*nv); print('linear syzygies:', len(Lsy))
L = [[{M1[x]: s[j*nv + x] for x in range(nv) if s[j*nv + x]} for j in range(5)] for s in Lsy]  # L[r][j] linear form
# find X with X L skew
rows = []
for i in range(5):
    for j in range(i, 5):
        for x in range(nv):
            row = [0]*25
            for r in range(5):
                row[i*5 + r] = (row[i*5 + r] + L[r][j].get(M1[x], 0)) % p
                row[j*5 + r] = (row[j*5 + r] + L[r][i].get(M1[x], 0)) % p
            rows.append(row)
Xs = null(rows, 25); print('skew-izers:', len(Xs))
X = [[0]*5 for _ in range(5)]
for v in Xs:
    cf = rnd.randrange(1, p)
    for i in range(5):
        for r in range(5): X[i][r] = (X[i][r] + cf*v[i*5 + r]) % p
assert rank(X) == 5, 'X not invertible'
Mm = [[{} for _ in range(5)] for _ in range(5)]
for i in range(5):
    for j in range(5):
        P_ = {}
        for r in range(5): P_ = plin(P_, pscale(L[r][j], X[i][r]))
        Mm[i][j] = P_
for i in range(5):
    for j in range(5): assert plin(Mm[i][j], Mm[j][i]) == {}, 'not skew'
# Pfaffians of M (4x4 sub-Pfaffians) and check M Pf = 0
def pf4(idx):
    a, b, c, d = idx
    return plin(plin(pmul(Mm[a][b], Mm[c][d]), pscale(pmul(Mm[a][c], Mm[b][d]), p-1)), pmul(Mm[a][d], Mm[b][c]))
Pf = []
for i in range(5):
    idx = [j for j in range(5) if j != i]
    Pf.append(pscale(pf4(idx), 1 if i % 2 == 0 else p-1))
for i in range(5):
    s = {}
    for j in range(5): s = plin(s, pmul(Mm[i][j], Pf[j]))
    assert s == {}, 'M Pf != 0'
print('rank span{Pf} =', rank([vec(f, 2) for f in Pf]), '; Pf vanish on Z:', all(peval(f, u) == 0 for f in Pf for u in U))
def Mat(u): return [[peval(Mm[i][j], u) for j in range(5)] for i in range(5)]
print('ranks M(u_t):', sorted(set(rank(Mat(u)) for u in U)))
# solve for m : V -> k^5 linear, M(u_t) m(u_t) = 0
rows = []
for u in U:
    Mu = Mat(u)
    for i in range(5):
        row = [0]*35
        for r in range(5):
            for x in range(nv): row[r*nv + x] = Mu[i][r]*u[x] % p
        rows.append(row)
msol = null(rows, 35); print('solutions m:', len(msol))
def mpoly(mv): return [{M1[x]: mv[r*nv + x] for x in range(nv) if mv[r*nv + x]} for r in range(5)]
def kappa(mv):
    m = mpoly(mv)
    g = []
    for j in range(5):
        s = {}
        for i in range(5): s = plin(s, pmul(Mm[i][j], m[i]))   # (M^T m)_j
        g.append(s)
    assert all(peval(gj, u) == 0 for gj in g for u in U)
    # symmetric tensor sum_j f_j (.) g_j in S^2(S^2 V*), coords on pairs of degree-2 monomials
    T = {}
    for f, gg in zip(Pf, g):
        for a, ca in f.items():
            for b, cb in gg.items():
                key = tuple(sorted((ix[2][a], ix[2][b])))
                T[key] = (T.get(key, 0) + ca*cb) % p
    tot = {}
    for f, gg in zip(Pf, g): tot = plin(tot, pmul(f, gg))
    assert tot == {}, 'sum f g != 0'
    keys = [(i, j) for i in range(len(M2)) for j in range(i, len(M2))]
    return [T.get(key, 0) for key in keys]
kap = [kappa(v) for v in msol]
rk = rank(kap); print('rank of kappa(m) over all solutions m:', rk)
# choose m1, m2 giving independent kappas
best = None
for a in range(len(msol)):
    for b in range(a+1, len(msol)):
        if rank([kap[a], kap[b]]) == 2: best = (a, b); break
    if best: break
m1, m2 = msol[best[0]], msol[best[1]]
mp1, mp2 = mpoly(m1), mpoly(m2)
wedge_ok = all(rank([[peval(c, u) for c in mp1], [peval(c, u) for c in mp2]]) == 2 for u in U)
print('m1(u_t) ^ m2(u_t) != 0 for all t:', wedge_ok)
# Jacobian of E^a_t = M(u_t) m_a(u_t) wrt (c_{ijx} (i<j), m1, m2)
skewidx = [(i, j, x) for i in range(5) for j in range(i+1, 5) for x in range(nv)]
J = []; blockranks = []
for u in U:
    block = []
    mv = [[peval(c, u) for c in mp] for mp in (mp1, mp2)]
    Mu = Mat(u)
    for a in range(2):
        for i in range(5):
            row = [0]*(70 + 70)
            for c, (ii, jj, x) in enumerate(skewidx):
                if i == ii: row[c] = (row[c] + u[x]*mv[a][jj]) % p
                if i == jj: row[c] = (row[c] - u[x]*mv[a][ii]) % p
            for r in range(5):
                for x in range(nv): row[70 + 35*a + r*nv + x] = Mu[i][r]*u[x] % p
            block.append(row)
    blockranks.append(rank(block)); J += block
print('per-point Jacobian ranks:', blockranks, ' total rank:', rank(J), '(need 91 = 13*7)')
# ---- Hensel / local-equation checks ----
# per point: select 7 independent rows (wrt (c,m) vars); the 3 remaining equations are forced to vanish by the identities
#   a^T(Na)=0, b^T(Nb)=0, b^T(Na)+a^T(Nb)=0  (a=m1(u), b=m2(u), N=M(u)) iff the 3x3 coefficient matrix on them is invertible.
ok_all = True; sel_rows = []
for t, u in enumerate(U):
    block = J[10*t:10*t+10]
    chosen = []
    for r in range(10):
        if rank([block[q] for q in chosen + [r]]) == len(chosen) + 1: chosen.append(r)
    rest = [r for r in range(10) if r not in chosen]
    a = [peval(c, u) for c in mp1]; b = [peval(c, u) for c in mp2]
    # equation index r: r<5 -> (Na)_r ; r>=5 -> (Nb)_{r-5}
    def coef(rel, r):
        if rel == 0: return a[r] if r < 5 else 0
        if rel == 1: return 0 if r < 5 else b[r-5]
        return b[r] if r < 5 else a[r-5]
    C3 = [[coef(rel, r) % p for r in rest] for rel in range(3)]
    good = len(chosen) == 7 and len(rest) == 3 and rank(C3) == 3
    ok_all &= good; sel_rows += [10*t + r for r in chosen]
print('per-point: 7 independent selected eqs + remaining 3 forced by identities:', ok_all)
Jsel = [J[r] for r in sel_rows]
print('rank of selected 91x140 Jacobian:', rank(Jsel), '(need 91 for Hensel)')
print('kappa_1, kappa_2 independent:', rank([kap[best[0]], kap[best[1]]]) == 2)
print('CERTIFICATE', 'OK' if (ok_all and rank(Jsel) == 91 and wedge_ok and rank(J) == 91) else 'FAILED', 'p =', p, 'seed =', seed)
# ---- sanity: Jacobian correctness via exact bilinear expansion E(P+d) - E(P) - J d = dM(u) dm(u) ----
dc = [rnd.randrange(p) for _ in range(70)]; dm = [[rnd.randrange(p) for _ in range(35)] for _ in range(2)]
def Mat_c(cvec, u):
    A = [[0]*5 for _ in range(5)]
    for c, (i, j, x) in enumerate(skewidx):
        A[i][j] = (A[i][j] + cvec[c]*u[x]) % p; A[j][i] = (A[j][i] - cvec[c]*u[x]) % p
    return A
c0 = [0]*70
for c, (i, j, x) in enumerate(skewidx): c0[c] = Mm[i][j].get(M1[x], 0)
mvecs = [m1, m2]
def mval(mv, u): return [sum(mv[r*nv + x]*u[x] for x in range(nv)) % p for r in range(5)]
okfd = True
dvec = dc + dm[0] + dm[1]
for t, u in enumerate(U):
    for a in range(2):
        A0 = Mat_c(c0, u); A1 = Mat_c([(x+y) % p for x, y in zip(c0, dc)], u); dA = Mat_c(dc, u)
        v0 = mval(mvecs[a], u); v1 = mval([(x+y) % p for x, y in zip(mvecs[a], dm[a])], u); dv = mval(dm[a], u)
        for i in range(5):
            E0 = sum(A0[i][r]*v0[r] for r in range(5)) % p; E1 = sum(A1[i][r]*v1[r] for r in range(5)) % p
            lin = sum(J[10*t + 5*a + i][q]*dvec[q] for q in range(140)) % p
            quad = sum(dA[i][r]*dv[r] for r in range(5)) % p
            okfd &= (E0 == 0) and ((E1 - E0 - lin - quad) % p == 0)
print('equations hold at P and Jacobian verified by exact expansion:', okfd)
