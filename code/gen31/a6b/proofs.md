# G31-A6b — proofs (status P = proof, unreviewed). Karam Q1.3 / Naslund P13, core case P = 12|34|56.

Notation as in gen31/a6/proofs.md. Tensors = multilinear forms on (F^n)^6, coordinates x1..x6.
Delta = Delta_{12|34|56} = [x1=x2][x3=x4][x5=x6], i.e. Delta(u) = <u1,u2><u3,u4><u5,u6>.
F5 types: A = 123|456, B = 125|346, C = 134|256, D = 13|2456, E = 14|2356; counts a,b,c,d,e; k = a+b+c+d+e.
Results hold over every field (Sections 1-3b need no closure; Sections 4-5 pass to the algebraic closure, which is harmless
for lower bounds: a decomposition over F is one over its closure).

## 0. Lemma KF (restricted flattening with kills) — the only tool of Sections 1-3
Let Delta = sum_{t<=k} T_t, T_t a Q_t-term. Let U_j <= F^n (j = 1..6) be subspaces such that for each pair {j,j'} in P the
pairing <.,.> restricted to U_j x U_j' is perfect, of dimension d_pair. Let X subset {1..6}.
(i) The X-flattening (rows indexed by coordinates in X, columns by the others) of Delta|U has rank prod_{pairs split by X} d_pair.
    (In bases where each pairing is the identity, Delta|U is a Kronecker product of identity matrices / vectors.)
(ii) A term prod_{K in Q} a_K(x_K) restricted to U has X-flattening equal (up to row/column permutation) to the Kronecker
    product of the X-flattenings of the a_K|U, hence rank <= prod_{K in Q} min(prod_{j in K cap X} dim U_j, prod_{j in K\X} dim U_j).
(iii) Kill: if K is a block of Q_t, j in K, S = K\{j}, and the U_s (s in S) are already fixed, then the functionals
    {a_K(u_S, .) : u_S in prod U_s} span a space of dimension <= prod_{s in S} dim U_s (multilinearity: spanned by basis
    vectors). If U_j is inside their common kernel, T_t|U = 0.
(iv) Pairing lemma: if W, W' <= F^n have codimensions c, c', the pairing on W x W' has rank >= n - c - c', so for every
    d <= n - c - c' there are U <= W, U' <= W' of dimension d with perfect pairing. (Take complements of the radicals, then
    dual bases and the first d vectors.)
Conclusion: if all killed terms vanish on U, then sum over surviving terms of the bound (ii) >= rank (i).
Order constraint used everywhere: the pairs are processed in an order pi0, pi1, pi2; a kill into a coordinate of pi_s may only
use sources in earlier pairs (so a coordinate's partner is never a source); codims are counted with the final dims of sources.

## 1. Theorem 1 (P). Rrk_{F5}(Delta) >= 2 sqrt(n) - 2 (every field). Also >= floor(sqrt n) by flattening alone.
Proof. Let t = d + e and p = floor(n/(t+1)) (>= 1 if t < n; if t >= n we are done). U1 = U2 = span(e_1..e_p).
D-terms a(x1,x3)b(..): kill into x3 (source x1): codim <= p per term. E-terms a(x1,x4)b(..): kill into x4 (source x1).
By (iv) choose U3, U4 inside the kernels, perfectly paired, of dimension q = n - pt >= n/(t+1) >= p. U5 = U6 = F^n.
X = {1,3,5}. Target rank p q n. Bounds (ii): A: block 123 -> min(pq, p) = p, block 456 -> min(n, qn) = n: A <= pn.
B: 125 -> min(pn, p) = p; 346 -> min(q, qn) = q: B <= pq.  C: 134 -> min(pq, q) = q; 256 -> min(n, pn) = n: C <= qn.
So a pn + b pq + c qn >= pqn, i.e. a/q + b/n + c/p >= 1, hence a+b+c >= min(p,q) = p.
Thus k >= t + floor(n/(t+1)) >= (t+1) + n/(t+1) - 2 >= 2 sqrt(n) - 2.
(Without kills: U1=U2 of dim p, rest full, X = {1,3,5}: A,B <= pn, C <= n^2, D <= n, E <= p^2 n, target pn^2 => k >= min(p, n/p).)
Remark (N/E): the exponent LP over all orders/dims/X/kill choices (killflat2.py, killflat3.py grid 12) gives exactly 1/2 for F5:
this method cannot beat sqrt(n) for F5.

## 2. Proposition 2 (P). Every proper subfamily of F5 has rank >= n (constant 1). Hence Rrk_{F5} >= min(n, 5), and
## Rrk_{F5}(Delta) = n for n <= 7 (every field).
(a) no A: slice x3=u3, x4=u4 with <u3,u4> != 0. Target <u3,u4>[x1=x2][x5=x6]. B -> a(x1,x2,x5)b(u3,u4,x6) (linear in x6),
    C, D, E -> (linear in x1) * (...). Restrict x6 to the kernel of the b B-forms, x1 to the kernel of the c+d+e forms.
    If b < n and c+d+e < n the restricted target is nonzero while all terms vanish. So k >= n.
(b) no B: slice x5=u5, x6=u6 (<u5,u6> != 0): A -> 123|4, C -> 134|2, D -> 13|24, E -> 14|23: Theorem A of a6/proofs.md (P+)
    gives k >= n.
(c) no C: slice x1,x2: A -> 3|456, B -> 5|346, D -> 3|456, E -> 4|356. Kill x3 (a+d forms), x4 (e), x5 (b): if a+d+e < n and
    b < n, contradiction as in (a). So k >= n.
(d) no D: X = {1,4,5}, full dims: A,B,C <= n^2, E <= n (block 14 lies in rows), target n^3 => k >= n.
(e) no E: X = {1,3,5}: A,B,C <= n^2, D <= n => k >= n.
Exact values: a decomposition with k < n terms has all five counts >= 1. exactlb.py enumerates every count vector with all
counts >= 1 and sum k <= n-1 and searches strategies of Lemma KF (all 6 pair orders, all kill choices allowed by the order
constraint, all dims, all 8 X); each such vector is refuted for n = 5, 6, 7 (e.g. n = 6, counts (1,1,1,1,1): p = 3, kill E into
x4, q = 3, X = {1,3,5}: 18 + 9 + 18 + 6 = 51 < 54). With the upper bound n (A-type: sum_v [x1=x2][x3=v] [x4=v][x5=x6]):
Rrk_{F5} = n for n <= 7. The method's lower bound is n-1 at n = 8, 9 (survivors e.g. (a,b,c,d,e) = (1,2,2,1,1)); 8 at n=10,
9 at n=12, 11 at n=16.

## 3. Theorem 3 (P). For every admissible R (P = 12|34|56 not finer than any Q in R): Rrk_R(Delta) >= floor(sqrt n) - 1.
Consequently (with A6's reviewed results for the other P): Rrk_R(Delta_P) >= c sqrt(n) for EVERY admissible (P,R) with d <= 6
(A6: >= 3n/4 for P != 12|34|56), and also for P = 1|23|45|67 at d = 7 (slice the singleton coordinate x1 at u1 with
sum(u1) != 0: Delta_P(u1,.) = sum(u1) Delta_{23|45|67}; P' <= Q|_{G minus 1} iff P <= Q). Karam's general bound: n^{3^{-2^{d+1}}}.
Proof. It suffices to treat R = R_max(12|34|56) (28 partitions; every admissible Q is finer than one of them, and a Q-term is
then a term of that member). Let p = floor(sqrt n). Six "crossing" types have a 2-block {i,j} joining an X-coordinate and a
non-X-coordinate of two different pairs (X = {1,3,5}):
  14|2356 (kill into x4, source x1), 1456|23 (into x3, source x2), 16|2345 (into x6, source x1),
  1346|25 (into x5, source x2), 1236|45 (into x5, source x4), 1245|36 (into x6, source x3).
Let t be the number of terms of these six types. If t >= n/p - 1 (>= sqrt(n) - 1) we are done. Otherwise process the pairs in
the order 12, 34, 56 (Lemma KF): U1 = U2 = span(e_1..e_p); W3, W4 = common kernels of the kill forms into x3, x4 (sources in
U1, U2: codim <= p per term); pairing rank >= n - pt >= p, choose U3, U4 of dim p; W5, W6 likewise (sources in pairs 12, 34),
U5, U6 of dim p. All t crossing terms vanish on U. X = {1,3,5}: target rank p^3. Every other member of R_max has bound (ii)
<= p^2 (list t111.txt, produced by table.py with all dims p; e.g. 136|245: min(p^2,p)*min(p,p^2) = p^2; 1|23456: 1*min(p^2,p^3);
12345|6: min(p^3,p^2)*1; 135|246: 1). Hence k - t >= p^3/p^2 = p.  QED
Remark (N/E): exponent LPs: kfgen.py (pair-order model, grid 4 and 12) gives exactly 1/2 for R_max and for F5; so 1/2 is the
limit of Lemma KF strategies. (An earlier, over-conservative model killflat2/3.py gave 1/4: it forbade kills into the second
coordinate of a pair beyond the partner's dimension; the pairing lemma (iv) makes that restriction unnecessary.)
Earlier weaker version (kept for the record): dims p, p^2, p^3 with only 136|245 killed gives n^{1/4} (check_rmax.py).

## 3b. Theorem 4 (P). d = 7, P = 12|34|567, every admissible R: Rrk_R(Delta_P) >= c n^{1/3} (c = 1/2 up to rounding).
Proof. R = R_max(12|34|567) (60 partitions) suffices. p = floor(n^{1/3}). U3 = U4 = span(e_1..e_p).
Types with 3,4 in different blocks: after fixing x1,x2,x5,x6,x7 to points, such a term is (function of x3)(function of x4):
rank <= 1 as a p x p matrix. Every type with 3,4 in one block has a "kill block" K and target j (check_d7.py, all 32 such
types): either j in {1,2} and K subset {3,4,j}, or j in {5,6,7} and K cap {5,6,7} = {j}; the sources K minus j lie in
{1,2,3,4}, so with x1,x2 fixed to points first the kill costs <= p^2 linear conditions on x_j per term.
Let t = number of terms of such types. If t >= n/(2p^2) we are done. Otherwise: W1, W2 = kernels of the kill forms into x1, x2
(sources in U3,U4), codims sum < n/2, so there are u1 in W1, u2 in W2 with <u1,u2> != 0 (pairing lemma). Then W5, W6, W7 =
kernels of the kill forms into x5,x6,x7 (sources in U3, U4, u1, u2), c5+c6+c7 < n/2; support lemma: the map
u5 -> diag(u5)|_{W6 x W7} has kernel of dim <= c6 + c7 (a nonzero u in the kernel has |supp u| <= c6 + c7, and a subspace all of
whose vectors have support <= s has dim <= s), so there are u5, u6, u7 in W5, W6, W7 with sum_x u5(x)u6(x)u7(x) != 0.
Evaluating x1,x2,x5,x6,x7 at these points: <u1,u2> delta(u5,u6,u7) [x3=x4]|_{U3 x U4} (rank p) = sum of the k - t surviving
terms, each of rank <= 1. So k - t >= p.  QED
With A6's (unreviewed, machine) d = 7 claim that all other P with d = 7 except 1|23|45|67 have linear bounds, and Theorem 3 for
1|23|45|67: every admissible (P,R) with d <= 7 has Rrk >= c n^{1/3}.
LP (kfgen.py grid 6, part-order model incl. X splitting the triple): exponent 1/3 is the best Lemma-KF strategy found for
R_max(12|34|567) (grid 4: 1/4). The optimum uses only the slicing structure above.

## 4. Reduction of the linear bound for F5 to a matrix-space statement (P for the reduction; the statement is H)
Lemma W-reduction (P). Suppose there are u3,u4,u5,u6 with <u3,u4> != 0, <u5,u6> != 0 and
   f_i(u3,u4,u6) = 0 for the b B-forms f_i := b-factor of the i-th B-term (block 346),
   g_j(u4,u5,u6) = 0 for the a A-forms g_j := b-factor of the j-th A-term (block 456).
Then c + d + e >= n.
Proof. Evaluate at x3..x6 = u3..u6: A and B terms vanish; C -> a(x1,u3,u4) b(x2,u5,u6), D -> a(x1,u3) b(x2,u4,u5,u6),
E -> a(x1,u4) b(x2,u3,u5,u6) are rank-one bilinear forms in (x1,x2); the target is a nonzero multiple of [x1=x2] (rank n).  QED
Claim H0 (H). For linear maps F_1..F_b : F^n -> Mat_n (F algebraically closed) and rho with b + rho <= eps n, there is z != 0
with min_c rank(I - sum_i c_i F_i(z)) > rho.
H0 (with rho = a+b) implies the hypothesis of Lemma W whenever a + 2b <= eps n; hence either a+2b > eps n or c+d+e >= n,
 so Rrk_{F5} >= eps n/2 (linear):
 choose z = u6 from H0 applied to F_i(z) := matrix of f_i(.,.,z) (rows x3, cols x4), u5 with <u5,u6> != 0, Y = {y : g_j(y,u5,u6)=0}
 (codim <= a). If no u4 in Y admits u3 with f_i(u3,u4,u6) = 0 for all i and <u3,u4> != 0, then u4 in span{F_i(u6) u4} for all
 u4 in Y (u3 exists iff u4 is not in that span), and Lemma LLD (a6/proofs.md, P+) gives c with rank(iota_Y - sum c_i F_i(u6)|_Y) <= b, so rank(I - sum c_i F_i(u6)) <= a+b,
 contradicting the choice of u6.
Compared with A6's Claim H (generic u in a subspace of codim O(m^2)), H0 only asks for ONE nonzero z.
Known cases of H0: b = 1 (A6's eigenvalue argument: F(z) = l(z) I + (rank <= rho) on a dense set, l linear, take z in ker l);
(H, sketch only) rho = 0 with a unique solution c(z) for every z (c would be a regular map F^n minus 0 -> F^b, homogeneous of
degree -1, impossible for n >= 2 by Hartogs). Section 5 gives a proved small-b version.

## 5. Partial result on Claim H0 (P): H0 holds whenever (b(b+1)+1) rho < n.
Proof. Suppose every z != 0 is bad. Let Z <= F^n be any subspace of dimension b+1. Gamma = {(z,c) : Phi(z,c) = mu I + E,
rank E <= rho} (Phi(z,c) = sum c_i F_i(z), bilinear; Phi factors through the linear map Phi~ on F^n (x) F^b). Gamma is
closed under scaling z. W = span{z (x) c : z in Z, (z,c) in Gamma} <= Z (x) F^b has dim D <= b(b+1); choose a basis
g_k = z_k (x) c_k of generators, and define mu linearly by mu(g_k) = mu_k (the scalar of g_k). For any generator g = z (x) c,
g = sum alpha_k g_k gives Phi~(g) = mu(g) I + (rank <= D rho) and also Phi~(g) = mu_g I + (rank <= rho); since (D+1) rho < n,
mu_g = mu(g). Extend mu to a bilinear tau on Z x F^b. The b linear conditions tau(z, .) = 0 have a solution z != 0 in Z.
z is bad: there is c with Phi(z,c) = I - E, rank E <= rho, so (z,c) in Gamma with mu_g = 1, but tau(z,c) = 0. Contradiction.
Consequence: Lemma W holds when (b^2+b+1)(a+b) < n (or the same with a in place of b, using the A-forms first), so
Rrk_{F5} >= n unless min(a,b)^2 (a+b) >~ n/3: only an n^{1/3}-type bound, weaker than Theorem 1. A linear bound needs H0 with
D ~ b (e.g. a version of the argument with dim Z = O(1)); open.

## 6. Lemma S (single-map case of H0, P) and the exact value Rrk_{F5} = 8 at n = 8 (P)
Lemma S. F algebraically closed, G : F^m -> Mat_n(F) linear, m >= 2, 2 rho < n. Then some y != 0 has rank(I - tG(y)) > rho
for every t in F.
Proof. Suppose every y != 0 is bad: rank(I - t_y G(y)) <= rho for some t_y (necessarily != 0). Then mu_y = 1/t_y is an
eigenvalue of G(y) with eigenspace of dim >= n - rho > n/2; it is the unique such eigenvalue, and rank G(y) >= n - rho.
V = {(y,mu) : rank(G(y) - mu I) <= rho} is closed in F^m x F and its projection contains F^m minus 0, so a component V0
dominates F^m. Over K = F(y), the coordinate mu of V0 gives an eigenvalue of the generic matrix G_gen with geometric
multiplicity >= n - rho > n/2, unique in K-bar, hence fixed by Aut(K-bar/K): mu^q in K (q = 1 in char 0, a power of p in char p).
mu is integral over F[y] (root of the monic characteristic polynomial), F[y] is integrally closed, so h := mu^q in F[y];
G_gen(lambda y) = lambda G_gen(y) gives h(lambda y) = lambda^q h(y): h is homogeneous of degree q. (If h = 0, G(y) has rank
<= rho on V0's image, hence for all y, contradiction.) V' = {(y,mu) : mu^q = h(y), rank(G(y) - mu I) <= rho} is closed,
contains V0, and V' -> F^m is finite, so its image is closed and dense: all of F^m. As m >= 2, pick y0 != 0 with h(y0) = 0:
(y0, 0) in V', i.e. rank G(y0) <= rho < n - rho <= rank G(y0). Contradiction.  QED
(This improves A6's m = 1 Claim-H case from 3 rho < n to 2 rho < n and needs only one y.)
Rule W1 (P). In an F5-decomposition, if H0 holds for the b maps F_i(z) (matrix of f_i(.,.,z), f_i = 346-factor of the B-terms)
or for the a maps G_j(y) (matrix of g_j(y,.,.) on (x5,x6), g_j = 456-factor of the A-terms) with rho = a + b, then c+d+e >= n.
 (F-version: Section 4. G-version: take u4 = y from H0, u3 with <u3,u4> != 0, Z = {u6 : f_i(u3,u4,u6) = 0} (codim <= b); if no
 u6 in Z admits u5 with g_j(u4,u5,u6) = 0 and <u5,u6> != 0 then u6 in span{G_j(u4) u6} on Z, and LLD gives
 rank(I - sum t_j G_j(u4)) <= a + b. Then evaluate at u3..u6: A, B vanish, C, D, E are rank one in (x1,x2).)
Rule W2 (P). Same with the slicing x1,x2,x5,x6 (pair 34 kept): forms f_i(u1,u2,u5) = 125-factor of the B-terms and
g_j(u2,u5,u6) = 256-factor of the C-terms; A -> a(u1,u2,x3) b(x4,u5,u6), D, E rank one in (x3,x4). If H0 holds for the b maps
or for the c maps with rho = b + c, then a + d + e >= n.
H0 is available for 1 map with 2 rho < n (Lemma S) and for s maps with (s^2+s+1) rho < n (Section 5).
exactlb2.py = exactlb + W1 + W2. n = 8: every count vector with k = 7 is refuted ((1,2,2,1,1), (2,1,2,1,1): W1 with a single
map, rho = 3, 6 < 8; (2,2,1,1,1): W2 with c = 1, rho = 3). Hence Rrk_{F5}(Delta) = 8 at n = 8 (every field).
n = 9, 10: the only surviving vector at k = 8 is (2,2,2,1,1) (would need H0 for 2 maps with rho = 4).

## 7. Theorem 5 (P, strategy machine-found and independently checked by check_d8.py): d = 8, P = 12|34|56|78, every
## admissible R: Rrk_R(Delta_P) >= c n^{1/6}.
Lemma KF with p = floor(n^{1/6}) /2: dims 1 (pair 12, i.e. points), p (34), p (56), p^2 (78); X = {4,6,8} (target rank p^4,
pair 12 not split); part order 34, 78, 56, 12. Of the 120 members of R_max, 100 have X-flattening bound <= p^3; the other 20
each have a block K and target j with all of K minus j in earlier parts, so a kill costs <= p^{6 e(S)} <= n^{5/6} linear
conditions per term (check_d8.py prints the check). Either the number t of these terms is >= c n^{1/6}, or all are killed
(codims < n/4 per coordinate; pairing lemma for each pair) and k - t >= p^4/p^3 = p.  QED
(The grid-4 LP had returned 0; grid 6 finds 1/6.)

## 8. Limits of the method (N/E, computational)
kfgen2.py (exponent LP over Lemma-KF strategies: part orders, all X, dims n^{j/grid}, kills from earlier parts):
 12|34|56: R_max and F5 -> 1/2 (grids 4, 12).  12|34|567: R_max -> 1/3 (grid 6).  12|34|56|78: R_max -> 0 at grid 4, 1/6 at grid 6.
 So exponents decay with d; a linear bound needs a genuinely different tool (Section 4-6).
