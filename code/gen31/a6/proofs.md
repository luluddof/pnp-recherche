# G31-A6 — proofs (status P = proof, unreviewed). Naslund Problem 13 / Karam Q1.3.

Notation. Coordinates G (|G| = d). A tensor is a multilinear form on F^n x ... x F^n (one copy per coordinate).
For Q a partition of G, a Q-term is prod_{K in Q} a_K(x_K). R-rank = min number of terms, each a Q-term for some Q in R
(Karam Def 1.1). Delta_P = prod_{J in P} delta_J, delta_J(x_J) = [all x_j, j in J, equal].
Throughout we may pass to the algebraic closure of F: an R-decomposition over F is one over F-bar, so lower bounds over F-bar
hold over F. So F is algebraically closed (in particular infinite) below.

## 0. Restricted/weighted objects
Data: subspaces U_j <= F^n with codim c_j; weights w_J in F^n for J in P. 
T = prod_{J in P} delta^w_J restricted to prod U_j, where delta^w_J(u_J) = sum_x w_J(x) prod_{j in J} u_j(x).
mu_J = |supp w_J| - sum_{j in J} c_j (|J|>=2);  m = min_{|J|>=2} mu_J.  Singleton part {j} is "alive" if w_J is not in U_j^perp.
Phi_c(P,R): whenever all singleton parts are alive, Rrk_R(T) >= c*m.   (Top level: U_j = F^n, w = 1: m = n.)

Fact A (pr of restricted weighted diagonal). For |J| = q >= 2: pr(delta^w_J |U) >= |supp w| - sum c_j.
 Proof: pr(delta^w_J) = |supp w| (restrict to supp^q, rescale one coordinate: identity of size |supp w|; Naslund Lemma 11, and
 pr <= |supp| trivially). Choose complements V_j, projections pi_j onto U_j along V_j. Telescoping
 T(x) = T(pi x_1..pi x_q) + sum_j T(pi x_1,..,pi x_{j-1},(1-pi)x_j,x_{j+1},..,x_q); the j-th summand is a sum of c_j terms
 phi(x_j)*S(x_rest) (pr <= 1 each, q >= 2), the first is (T|U) composed with projections (pr <= pr(T|U)). So pr(T) <= pr(T|U)+sum c_j.
Fact B. If m >= 1 and singletons alive then T != 0 (each factor is a nonzero form in disjoint variables).

## 1. Moves (each proves Phi(P,R) from Phi of a smaller instance)
Base: P = {G} single part, R without the trivial partition: each Q-term has pr <= 1, so Rrk >= pr(T) >= m (Fact A).
T1 (singleton-block annihilation). Q in R has a block {j}, j not a singleton part of P. Q-terms are a_i(x_j) B_i(x_rest), i<=r_Q.
 Replace U_j by U_j cap {a_i = 0 for all i} (codim +r_Q). Q-terms vanish; mu drops by <= r_Q. If R\{Q} nonempty, the other
 k - r_Q terms give an (R\{Q})-decomposition: k - r_Q >= c(m - r_Q), so k >= c m (c<=1). If R = {Q}: T|U' = 0, so by Fact B m - r_Q <= 0, k >= m.
T3' (partial slicing). S nonempty proper subset of G; P' = {J\S}, R' = {Q|_{G\S}}; require P' not finer than any Q' in R'.
 Evaluate T at generic u_s in U_s (s in S): parts inside S give nonzero scalars; a part J meeting S gets weight w_J * prod_{s in J cap S} u_s
 whose support is >= |supp w_J| - sum_{s} c_s (only <= c_s points x have e_x in U_s^perp, distinct e_x independent), so mu does
 not decrease; a part with |J\S| = 1 stays alive (generic). Each Q-term becomes a Q'-term. So Phi_c(P',R') => Phi_c(P,R).
T6 (Lemma X slice). J in P with |J| = 3, S = J, P' = P\{J}. Q is "fatal" if P' is finer than Q|_{G\J} (or P' empty/all singletons).
 Require: every fatal Q has a block K subset of J with |K| <= 2. Choose u_J by Lemma X_w below on the forms a_K(u_K) of all fatal
 terms (r_f of them). If r_f < 3m/4 a point exists with all fatal terms 0 and delta^w_J(u_J) != 0; remaining terms form an
 R'-decomposition (R' = non-fatal restrictions) of a nonzero multiple of T' => k - r_f >= c m (or contradiction if R' empty).
 So k >= min(3/4, c) m.
T7 (flattening, P all pairs). If every part is a pair and X|Y is a bipartition separating each pair, with
 e = max_Q sum_{K in Q} min(|K cap X|,|K cap Y|) <= s-1 (s = #pairs): restrict each pair to m-dim subspaces with perfect pairing,
 the X|Y flattening of T has rank m^s and every Q-term has flattening rank <= m^e, so k >= m^{s-e} >= m.
T8 (merging two coordinates, top level only, no subspace restriction): restricting x_i = x_j maps Delta_P to Delta_{P v ij} and
 Q-terms to (Q v ij)-terms.  (Not needed in any derivation found.)

## 2. Lemma X_w (P)
Setting: three coordinates 1,2,3 (a part J), subspaces U_j (codim c_j), weight w with support s, mu = s - c1-c2-c3.
Forms: linear forms on single coordinates (r_0 total) and bilinear forms d^(k)_t on the pair {1,2,3}\{k} (r_k of them).
r = r_0 + r_1 + r_2 + r_3. If r + min(r_1,r_2,r_3) < mu then there is (u1,u2,u3) in U with all forms 0 and
delta^w(u1,u2,u3) = sum_x w(x)u1(x)u2(x)u3(x) != 0.
Proof. Relabel so that r_1 = min. Absorb linear forms into the U_j (c'_j = c_j + #linear forms on j).
 For u1 in U'_1 put K2 = U'_2 cap {d^(3)_t(u1,.) = 0}, K3 = U'_3 cap {d^(2)_t(u1,.) = 0}, D(u2,u3) = sum w u1 u2 u3 = diag(w u1).
 If no good (u2,u3) exists for this u1, then for every u2 in K2 the functional D(u2,.)|K3 vanishes on the common kernel of the
 e_t(u2,.)|K3 (e_t = d^(1)_t), i.e. Dhat u2 in span{Ehat_t u2} (operators K2 -> K3^*).
 Lemma LLD (F infinite): if D u in span{E_1 u..E_s u} for all u then rank(D - sum c_t E_t) <= s for some c.
  Proof: k = max_u dim span{E_t u}, attained at u0 with E_1u0..E_ku0 independent. For any v, a k x k minor p(eps) of
  [E_t(u0+eps v)]_{t<=k} has p(0) != 0; for p(eps) != 0 the span of all E_t(u0+eps v) is spanned by t<=k, so by Cramer
  p(eps) D(u0+eps v) = sum_t q_t(eps) E_t(u0+eps v) for infinitely many eps, hence identically. With lambda_t = q_t/p (power
  series), c_t = lambda_t(0) (independent of v by independence at u0); the eps^1 coefficient gives
  (D - sum c_t E_t) v = sum lambda'_t(0) E_t u0 in span{E_t u0}. So rank <= k <= s.  QED
 Hence rank(diag(w u1) - N) <= r_1 + codim K2 + codim K3 <= rho := r_1 + c'_2 + r_3 + c'_3 + r_2 for some N in E1 = span{d^(1)_t}.
 If this happens for every u1 in U'_1: Claim G. W = {(u,c) in U'_1 x F^{r1}: rank(diag(w u) - sum c_t N_t) <= rho} is closed,
 invariant under (u,c) -> (lambda u, lambda c), projects onto U'_1. Some component W_i projects densely, dim W_i >= n - c'_1;
 W_i is scaling-invariant (connected group permuting finitely many components) and closed, so contains (0,0). The fibre of
 W_i -> closure(pi_c(W_i)) (dim <= r1) over c = 0 is nonempty, so has dimension >= n - c'_1 - r1 (fibre dimension theorem).
 But it lies in {u in U'_1 : |supp(w u)| <= rho}, a finite union of linear spaces of dim <= rho + (n - s). Hence
 s - c'_1 - c'_2 - c'_3 <= 2 r_1 + r_2 + r_3, i.e. mu <= r + r_1. Contradiction.  QED
 (With r_1 <= r/3: success whenever r < 3 mu/4.)

## 3. Consequences
(a) (P) d <= 5: for every P and every R with P not finer than any Q in R: Rrk_R(Delta_P) >= n (derivations with T1, T3' only,
    constant c = 1; machine search scripts/moves.py over P with R = R_max(P); monotonicity R < R_max gives all R).
    In particular d = 4, P = 12|34: Rrk = n whenever R contains a partition coarser-or-equal to 12|3|4 or 1|2|34
    (upper bound sum_j [x3=j][x4=j][x1=x2]); otherwise R < {13|24,14|23}, which is Naslund's Problem 12 (rank between n and n^2).
(b) (P) d = 6: all P except 12|34|56: Rrk >= n, except P = 123|456 where Rrk >= 3n/4 (T6 used).
    For the 6-family M = {1234|56,1235|46,1236|45,12|3456,13|2456,1456|23} (minimal family defeating T1+T3'):
    Rrk_M(Delta_{123|456}) = n exactly (two-sided Lemma X: if r_beta < 3n/4 then r_alpha >= n, and symmetrically).
(c) d = 6, P = 12|34|56: T1,T3',T6,T7,T8 do not prove Phi for R_max (28 partitions). The 3-cyclic family
    {123|456,125|346,134|256} is handled by T7 (X = 135): Rrk = n. Minimal families defeating all moves have 5 members, e.g.
    F5 = {123|456,125|346,134|256,13|2456,14|2356}.
    Finer statement (sub12.py, T1+T3'+T7 only, constant 1): for P = 12|34|56, Rrk >= n whenever R contains no partition finer
    than a "3|3 split" bipartition (123|456,125|346,126|345,124|356,134|256,156|234 and relabelings: one block = a part + 1 point),
    OR R contains no partition finer than a "cross 4|2" bipartition (2-block = two points from different parts, e.g. 13|2456).
    Open core: R containing both kinds. Smallest such minimal family F5 (5 members). E(F2): Rrk_F5 = n for n = 2,3,4.
    "Triangular kill" (generalised T1 with blocks having one restricted coordinate) also fails on the cyclic triple.
(d) d = 7 (moves2.py, constant >= 3/4): only P = 12|34|567 and 1|23|45|67 (the latter contains 12|34|56) are not proved with R_max.
(e) Lemma V reformulation (P): if Delta_P(u) != 0 can always be achieved on the common zero set of r < c*m multilinear forms, each
    living on a block that cuts some part of P, then Rrk_R(Delta_P) >= c*m for every admissible R (every Q not coarser than P has
    such a block; choose one per term). Lemma X is Lemma V for P = {123} (c = 3/4). Lemma V for P_S = 12|34 would settle d = 6.

## 4. Explicit short proofs (for review)
Theorem A (d = 4, P = 12|34, any admissible R). Rrk_R([x1=x2][x3=x4]) >= n.
 Proof. Every admissible Q is finer than one of 123|4,124|3,134|2,234|1,13|24,14|23, so assume R is these six (monotonicity,
 Naslund Prop. 9). Let r_j = number of terms whose type has singleton block {j}, s,t = numbers of 13|24 and 14|23 terms.
 Let U_j = common kernel of the r_j linear forms a_i(x_j) of those terms (codim <= r_j). On U = prod U_j all singleton-type
 terms vanish. delta_34 restricted to U3 x U4 has rank >= n - r3 - r4. If n - r3 - r4 <= 0 we are done (k >= r3 + r4 >= n).
 Else pick u3 in U3, u4 in U4 with delta_34(u3,u4) = 1 and evaluate: delta_12|U1 x U2 (rank >= n - r1 - r2) equals a sum of
 s + t bilinear forms of rank <= 1 (a(u1,u3)b(u2,u4) or a(u1,u4)b(u2,u3)). So s + t >= n - r1 - r2 and k >= n.  QED
 Upper bound n whenever R contains a partition coarser or equal to 12|3|4 or 1|2|34. Otherwise R < {13|24,14|23}: this is
 exactly Naslund's Problem 12 (relabel 2<->4), where the rank lies in [n, n^2] and n^{1+eps} is open.
Theorem B (d = 6, P = 123|456, M = {1234|56,1235|46,1236|45,12|3456,13|2456,1456|23}). Rrk_M = n.
 Proof. Upper: sum_v [x1=x2=x3=x4=v][x5=x6=v]. Lower: alpha-terms a(x_A,x_j)b(x_{B\j}) (j in B={4,5,6}), beta-terms
 c(x_B,x_i)d(x_{A\i}) (i in A={1,2,3}). If #beta < 3n/4, Lemma X (forms d on pairs of A, r + r_min <= 4r/3 < n) gives u_A with all
 beta-terms zero and delta_A(u_A) != 0; evaluating at u_A, delta_A(u_A)*Delta_B = sum of alpha-terms, each of partition rank 1 on
 B, so #alpha >= pr(Delta_B) = n. Symmetrically. Hence either k >= n or #alpha,#beta >= 3n/4.  QED

## 5. Route to the open core 12|34|56 (H = heuristic, not a proof)
Slicing S = {1,2,3,4} reduces R_max(12|34|56) to "Lemma V for P_S = 12|34" (forms on blocks 1..4, 13,14,23,24, 123,124,134,234).
Choosing (u1,u3) first and using LLD, what is missing is
 Claim H: for linear maps A_1..A_m : F^n -> Mat_n there is a subspace U' of codim O(m^2) such that for generic u in U',
 min_c rank(I - sum c_t A_t(u)) > n/C.
 (Obstacle example A(u) = l(u) I: bad for generic u, good on ker l. Case m = 1 is proved (P): if generic u is bad with
 rho < n/3, the eigenvalue of multiplicity >= n - rho is additive and homogeneous in u, hence a linear form l, and A(u) - l(u)I has
 rank <= rho; restrict to ker l.) For m >= 2 the subspace L_lin(u) of "almost scalar" combinations can vary with u; an
 iteration (restrict, L_lin grows, <= m rounds) looks plausible but is not written. If Claim H holds, Lemma XP and hence a
 linear bound for every (P,R) with d <= 6 would follow (with constants), modulo checking genericity bookkeeping.
 Attempted induction for Claim H (16:40): with Lambda(u) = {c : nu(Psi(u,c)) <= rho}, nu(M) = min_a rank(M - aI), the
 "scalar part" alpha is linear on span Lambda(u) and bilinear in (u,c) when span Lambda(u) is generically constant; restricting
 to the kernel and inducting on m works but the threshold grows by a factor ~ m per round, so it only gives Claim H for
 m = O(1) maps, not m ~ eps*n as needed. Status: open.
