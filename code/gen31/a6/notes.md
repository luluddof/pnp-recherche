# G31-A6 notes — Naslund Problem 13 / Karam Q1.3 (R-rank of Delta_P)
Start 15:37 UTC 30/11/2026.
## Definitions (Lit: Karam arXiv:2310.11356 Def 1.1, Q1.3)
R-rank 1: T(x)=prod_{J in Q} a_J(x_J) for some Q in R. Rrk = min #terms. Delta_P = prod_{J in P} [all x_j equal, j in J].
Q1.3: P not finer than any Q in R: what is Rrk Delta_P? Karam Thm 1.4: >= n^{3^{-2^{d+1}}}. "linear bound plausible", no simple proof of >= n.
Karam simple cases: Ex 3.3 (some part J0 of P not contained in any block of any Q => >= n by slicing).
## Finding 1 (P, trivial): scout's config d=4,P=12|34,R={13|24,14|23,3|124,4|123} is NOT hard:
part {3,4} of P lies in no block of any Q, so Karam Ex 3.3 slicing (fix x1=x2=1) gives >= n; and Sum_j [x3=j]*([x1=x2][x4=j]) (Q=3|124) gives <= n. Rrk = n exactly for all n, all fields.
## Literature check (15:45)
Karam 2310.11356 only v1 (no update). arXiv listing search: no follow-up on Q1.3. Brand-Kaski-Wang 2607.02241 (ESA 2026) uses Naslund partition ranks
for circuit lower bounds, does not cite Karam/address Q1.3. Omar 2208.06932 (partition indicators) unrelated. export.arxiv.org API blocked by proxy.
## Finding 2 (P): restricted-subspace framework. Phi(P,R): for subspaces U_j (codim c_j) and weights w_J, Rrk(Delta^w_P|U) >= m(U):=min_{|J|>=2}(|supp w_J| - sum_{j in J} c_j)
(singleton parts must be alive). Moves: T1 = Q has singleton block {j} (j not P-singleton): annihilate span of a_i(x_j) in U_j -> drop Q.
T3' = partial slicing at generic u_S (needs P' = P|S^c not finer than any Q|S^c). Base = P single part (Naslund pr lemma + pr(T)<=pr(T|U)+sum c).
Search scripts/moves.py: proves Phi(P,R_max(P)) for ALL P with d<=5 => Rrk Delta_P >= n for every (P,R) with d<=5 (P). So d=4 P=12|34 fully: Rrk = n whenever
R contains a partition >= 12|3|4 or >= 1|2|34; otherwise R < {13|24,14|23} = Naslund Problem 12 (rank in [n, n^2]).
d=6: fails only for P=123|456 and P=12|34|56 (with R_max). Minimal failing family for 123|456: M = {1234|56,1235|46,1236|45,12|3456,13|2456,1456|23} (all six 4+2 splits).
## Exact (E, F2, SAT scripts/sat_rrk.py): Rrk_M(Delta_{123|456}) = 2,3,4 for n=2,3,4 (upper bound n by 1234|56; k=n-1 UNSAT over all type multisets).
## Finding 3 (P, 16:20): Rrk_M(Delta_{123|456}) = n for the 6-family M (all fields). Proof via:
 Lemma LLD (Amitsur-type, F infinite): if Du in span{E_1u..E_su} for all u, then rank(D - sum c_t E_t) <= s. (perturbation u0+eps v, Cramer, derivative.)
 Claim G (cone + fiber-dimension): if for all u, diag(u) in E + {rank<=rho} with dim E = m, then rho >= n - m.
 Lemma X: bilinear forms d^(k)_t on the pair of coords != k (k=1,2,3), r = r1+r2+r3, r + r_min < n => exists (u1,u2,u3) with all forms 0 and sum_x u1u2u3 != 0.
 Then: beta-terms c(x_B,x_i)d(x_{A\i}) killed by u_A if r_beta < 3n/4, leaving pr(Delta_B)=n <= r_alpha. Symmetric => k >= n.
## Exact / numeric checks (16:15)
E (F2, SAT): R_max-rank = 3 at n=3 for P=12|34, 12|345, 1|23|45 (consistent with Thm d<=5). Scout config at n=3: k=2 UNSAT (=3).
E (F2): F5={123|456,125|346,134|256,13|2456,14|2356}, P=12|34|56: rank 2,3,4 at n=2,3,4. R_max(12|34|56) (28 types): rank 3 at n=3.
N (real LS, scripts/border_ls.py): best k=n-1 approximation residual = n^2 exactly (n=2,3) for F5; mixing types never helps
  (suggests border R-rank also = n, i.e. no cancellation phenomenon at small n).
d=7 landscape (moves2.py with T6,T7): only P = 12|34|567 and 1|23|45|67 unproved with R_max.
Key reformulation (P): "Lemma V" (vanishing version): if every family of r < c*m multilinear forms, each on a block cutting some
 part of P, has a common zero u with Delta_P(u) != 0, then Rrk >= c*m (each Q not >= P has a block cutting a part; pick it per term).
 Lemma X = Lemma V for P = {123}. Lemma V for P = 12|34 (on blocks 1,2,3,4,13,14,23,24,123,124,134,234) would close d=6 (12|34|56).
 Obstacle: forms like l(u2)*delta_34(u3,u4) force special (non-generic) choices; generic-choice + LLD arguments fail.
## 16:25 status: see proofs.md (full write-up). 12|34|56 core (3|3-split + cross 4|2 types together) open; F5 minimal.
Scripts: scripts/moves.py (T1,T3'), scripts/moves2.py (+T6,T7), scripts/moves3.py (+T8 merge), scripts/minfail*.py, scripts/sub12*.py,
scripts/sat_rrk.py (F2 SAT exact ranks), scripts/border_ls.py (numeric). Logs: sat_*.log.
## 16:30 Claim H route recorded in proofs.md section 5 (H). Not proved for m >= 2. Stopping proof attempts on the core.
## 16:40 final: report sent. No running processes.
