# G31-A5 — proofs of conjectured generating functions in the OEIS (mostly Peter Bala's)

Conventions. (a;q)_n = prod_{k=0}^{n-1} (1 - a q^k), (a;q)_0 = 1. Identities are identities of formal power series.
For the "Fishburn-type" entries (q = 1+x, q = 1-x, q = 1/(1+x), ...) they live in Q[[x]]: each factor 1 - q^k
is O(x), so (q;q)_n, (q;q^2)_n, ... are O(x^n) and the sums converge x-adically; pairing consecutive terms or
substituting x -> (series without constant term) is legitimate.
Labels: P = written proof (unreviewed); E = exact computer check (scripts in code/, outputs in out/).
Status of every conjecture checked on 2026-11-30 from the entry text, https://oeis.org/history?seq=A......
and https://oeis.org/draft/A...... (pending edits). Raw pages in dl/ (untrusted, read only).

Difficulty scale: T = trivial (a few lines, telescoping / expanding a Lambert series / reading off the definition);
M = moderate (needs a classical q-series identity or a small bijection); N = genuinely nontrivial.

SUMMARY (all checked 2026-11-30: conjecture still stated in the entry; "pending" = someone else has a proposed edit)
| entry(s) | conjecture (author) | result | difficulty | sect. |
|---|---|---|---|---|
| A048285, A138155 | Bala 2017 g.f. (nondecreasing-peak Dyck paths) | P+E (bijection) | M- | 1 |
| A143062 (2 conj.), A203568 (+ general-N family, explicit P(N,x)) | Bala 2021/2025 false-theta g.f.s | P+E (Rogers-Fine x2 + telescoping) | M | 2 |
| A118301, A118302 | Bala 2021 | P+E; PENDING claim by A. Y. Wang (Nov 25-26 2026, no proof) | M (reduces to A143062) | 2 |
| A053253 | Bala 2024 | P+E | T | 3 |
| A113411 (3 g.f.s) | Bala 2021 | P+E | T | 4 |
| A033686 (2 g.f.s) | Bala 2021 | P+E | T | 5 |
| A292042 | Bala 2021 | P+E | T | 6 |
| A158691, A289313, A179525 (b), A158690, A138265 | Bala 2017-2023 | P+E | T | 7 |
| A179525 (a) | Bala 2017 | P+E (corollary of Andrews-Jelinek 2014) | T given lit. | 7c |
| A207569 (3 g.f.s), A215066 | Bala 2020-21 | P+E (self-contained proof of Andrews-Jelinek G1=G2 at new points) | N- | 7e |
| A097042, A376628 (2), A053254 | Bala 2021/2025 | P+E | T | 8 |
| A163945, A171814 | Bala 2013 | P+E | T | 9 |
| A022493 (2) | Bala 2021 | P+E | T | 10a |
| A194530 (2) | Bala 2023 | P+E (via Andrews-Jelinek F1=F3; general [z^m] formula) | M | 10b |
| A006958 (Hanna CF), A225114 | Hanna 2005 (unproved formula), Kurkov 2024 | P+E | M | 11 |
| A226513, A226515, A226738, A226739, A226740 | Bala 2023 S-fractions | P+E (Meixner) | M- | 13 |
| A004123, A305404, A354242, A354253, A352117, A276371, A365777, A365782, A365794, A346982-A346985, A365555-A365557, A162314, A079641, A195204, A195205 | Bala 2020-2025 S-fractions (+ general conj. in A346982/A365555) | P+E (Meixner, one theorem) | M- | 14 |
| A000182, A024283 | Bala 2025 CF | P+E (odd contraction of Stieltjes CF) | M- | 15 |
| A320591, A090238, A204021 | Bala | P+E | T | 16 |
| A028362 | Bala 2023 S-fraction | P+E (Al-Salam-Carlitz I) | M- | 17 |
| A390208, A389343, A129509 (Bala + Arndt), A167638, A371798, A038991 | various | P+E | T | 12 |
| skipped: A343093 (proved by M. V. Prizmic, pending Nov 28 2026), A330889/A066999/A213421 (already proved), A333561/2 (follow from Lamphier's A333560), A365847 (depends on unproved identification in A260332), A308745, A125054, A274052-family, A000657, A002114, A005411/2, A208730 (not attempted / not solved) |

====================================================================================================
## 1. A048285 and A138155 — Dyck paths with nondecreasing peaks        [P, E; difficulty M- (bijection)]

A048285: a(n) = number of Dyck paths of semilength n with nondecreasing peaks.
A138155: T(n,k) = same, with height of last peak equal to k.
Conjecture (Bala, Mar 31 2017), in both entries:
  Sum_{n>=0} (x(1-x))^n / prod_{i=2..n+1}(1 - 2x + x^i)    resp.    Sum_{n>=1} (t x (1-x))^n / prod_{i=2..n+1}(1 - 2x + x^i).

Proof. 1 - 2x + x^{j+1} = (1-x) - x(1-x^j) = (1-x)(1 - x - x^2 - ... - x^j), hence
  x(1-x)/(1 - 2x + x^{j+1}) = x C_j(x),  C_j(x) := 1/(1 - x - ... - x^j)  (compositions with parts <= j),
and the n-th term is t^n x^n C_1(x) C_2(x) ... C_n(x). It remains to show that
  1 + Sum_{n>=1} t^n x^n prod_{j=1..n} C_j(x)
is the g.f. of these paths by semilength (x) and height of last peak (t).
Let P be a nonempty Dyck path with peaks h_1 <= ... <= h_k = n. Each up-step either reaches a height never reached
before ("record step"; exactly n of them, one per level 1..n) or not. Every down-run except the final descent starts
at some peak of height j, has a length d in {1..j}, and (since the next peak is >= j) the next up-run first re-climbs
these d steps (non-record) before making record steps. Thus semilength = n + (sum of lengths of the non-final
down-runs). Map P to (n; s_1, ..., s_n), where s_j is the sequence (in order) of lengths of the non-final down-runs
starting at a peak of height j: a composition with parts in {1..j} (possibly empty).
Inverse: given n and s_1..s_n, start with one up-step; for j = 1..n: for each part d of s_j do d down-steps then
d up-steps (allowed since d <= j); then, if j < n, one up-step; finally descend n steps. This yields a Dyck path whose
peaks are at heights 1..n in nondecreasing order, the last one at height n, and the two maps are mutually inverse.
Weights: x^{n + sum of all parts} t^n, which gives the claimed series. QED

E: Bala's series = the entry's proven g.f. to x^399 (code/verify.py) and = brute-force DP count to n = 60;
bivariate series = proven bivariate g.f. of A138155 to x^39 (code/verify2.py).
Status: both conjectures still stated; no pending edit; no proof in the entry.

Ready-to-submit, A048285:
  Peter Bala's conjectural g.f. is correct. Since x*(1-x)/(1-2*x+x^(j+1)) = x/(1-x-x^2-...-x^j), the n-th term equals
  Product_{j=1..n} x/(1-x-x^2-...-x^j). In a path with nondecreasing peaks whose last peak has height n, the n up-steps
  that first reach the heights 1..n give x^n; every other down-run starts at a peak of some height j, has length in
  {1..j} and is immediately re-climbed. Recording, for each j = 1..n, the sequence of these down-run lengths gives a
  bijection with n-tuples of compositions whose j-th member has parts <= j. - [name], Nov 30 2026
Ready-to-submit, A138155:
  Peter Bala's conjectural g.f. is correct: in the bijection described in A048285 the exponent of t is the height
  of the last peak. - [name], Nov 30 2026

====================================================================================================
## 2. Fine's false theta function: A143062, A203568, A118301, A118302          [P, E; difficulty M]

F(q) := Sum_{k>=0} q^{k(3k+1)/2}(1 - q^{2k+1}) = 1 - q + q^3 - q^6 + q^7 - ...  (g.f. of A143062; A203568 = 1 - F).

Conjectures.
 (A143062-1, Bala Feb 04 2021)  F(x) = 1 + Sum_{n>=0} (-1)^n x^{2n-1}/prod_{k=1..n}(1 + x^{2k-1}).
    Remark: as printed the n = 0 term is x^(-1); the sum must start at n = 1 (then it is true).
 (A203568, Bala Feb 11 2021)  1 - F(x) = Sum_{n>=1} (-1)^(n+1) x^(2n-1)/prod_{k=1..n}(1 + x^(2k-1))  (same statement).
 (A143062-2, Bala Jan 19 2025)  F(x) = (1/(1+x)) (2 - Sum_{n>=0} (-1)^n x^{3n}/prod_{k=1..n}(1 + x^{2k})).
 (A118301, Bala Feb 11 2021)  g.f. of #{partitions of n into distinct parts with largest part == n (mod 2)} =
    lim_{N->oo} Sum_{n=0..2N+1} (-1)^(n+1)/prod_{k=1..n}(1 - x^(2k-1)).
 (A118302, Bala Feb 11 2021)  complement (largest part not == n mod 2) = lim_{N->oo} Sum_{n=1..2N} (-1)^n/prod_{k=1..n}(1 - x^(2k-1)).

Tools.
 (RF) Rogers-Fine identity [N. J. Fine, Basic Hypergeometric Series and Applications, AMS 1988, eq. (14.1)]:
   for |q| < 1, |t| < 1:  Sum (aq;q)_n t^n/(bq;q)_n = Sum (aq;q)_n (atq/b;q)_n b^n t^n q^{n^2}(1 - a t q^{2n+1})/((bq;q)_n (t;q)_{n+1}).
   Limits used: (RF0) a = 0:  Sum t^n/(bq;q)_n = Sum b^n t^n q^{n^2}/((bq;q)_n (t;q)_{n+1});
   (RFoo) t -> t/a, a -> oo:  Sum (-t)^n q^{n(n+1)/2}/(bq;q)_n = Sum (-1)^n q^{n(n+1)/2} (tq/b;q)_n b^n t^n q^{n^2}(1 - t q^{2n+1})/(bq;q)_n.
 (SYM) Sum_{n>=0} t^n/(x;p)_{n+1} = Sum_{n>=0} x^n/(t;p)_{n+1}: expand 1/(x;p)_{n+1} = Sum_m [n+m, m]_p x^m
   (q-binomial theorem, Andrews, The Theory of Partitions, Thm 3.3); the double sum is symmetric in (t, x).

Lemma 1. d_m := q^{m(m-1)/2}/(-q;q)_m satisfies Sum_{m=0}^{M} d_m = 2 - q^{M(M+1)/2}/(-q;q)_M; so Sum_{m>=0} d_m = 2.
 Proof: induction; q^{M(M-1)/2}/(-q;q)_{M-1} - q^{M(M+1)/2}/(-q;q)_M = q^{M(M-1)/2}((1+q^M) - q^M)/(-q;q)_M = d_M.
Lemma 2. Sum_{m>=0} (-1)^m d_m = 2 - 2F(q).
 Proof: (RFoo) with b = -1, t = 1/q (for fixed |q| < 1 both sides of (RFoo) are entire in t, so t = 1/q is allowed). LHS = Sum (-1)^m q^{m(m-1)/2}/(-q;q)_m. On the right (-1;q)_n/(-q;q)_n = 2/(1+q^n)
 (n >= 1) and 1 - t q^{2n+1} = 1 - q^{2n}; the n-th term is 2 q^{n(3n-1)/2}(1 - q^n) for n >= 1 and 0 for n = 0.
 Sum_{n>=1} 2(q^{n(3n-1)/2} - q^{n(3n+1)/2}) = 2 - 2F(q).
Corollary 3. Sum_{m odd} d_m = F(q), Sum_{m even} d_m = 2 - F(q).
Lemma 4 (Somos' formula in A143062). T(q) := Sum_{j>=0} (-q)^j/(-q^2;q^2)_j = F(q).
 Proof: (RF0) in base q^2 with b = -1 (bq^2 = -q^2) and t = -q: T = Sum_j q^j q^{2j^2}/((-q^2;q^2)_j (-q;q^2)_{j+1})
 = Sum_j q^{j(2j+1)}/(-q;q)_{2j+1} = Sum_j d_{2j+1} = F by Corollary 3.

Proof of A143062-1 / A203568. B(q) := Sum_{n>=1} (-1)^n q^{2n-1}/(-q;q^2)_n = -q Sum_{k>=0} (-q^2)^k/(-q;q^2)_{k+1}.
 By (SYM) with p = q^2, t = -q^2, x = -q: B = -q Sum_j (-q)^j/(-q^2;q^2)_{j+1} = Sum_{j>=1} (-q)^j/(-q^2;q^2)_j = T - 1.
 By Lemma 4, 1 + B = F. QED
Proof of A143062-2. Let v_j = 1/(-q^2;q^2)_j, so q^{2j+2} v_{j+1} = v_j - v_{j+1}, hence q^{3n} v_n = q^n (v_{n-1} - v_n) (n >= 1).
 S := Sum_{n>=0} (-1)^n q^{3n} v_n = 1 + Sum_{n>=1} (-1)^n q^n v_{n-1} - Sum_{n>=1} (-1)^n q^n v_n = 1 - qT - (T - 1) = 2 - (1+q)T.
 So (2 - S)/(1+q) = T = F. QED
Proof of A118301 / A118302. With u_n = 1/(x;x^2)_n, pairing consecutive terms,
 Sum_{n=0..2N+1} (-1)^{n+1} u_n = Sum_{m=0..N} x^{4m+1}/(x;x^2)_{2m+1},  Sum_{n=1..2N} (-1)^n u_n = Sum_{m=1..N} x^{4m-1}/(x;x^2)_{2m},
 so the limits are O1(x), O3(x) := g.f.s of partitions into odd parts with largest part == 1, resp. 3 (mod 4)
 (x^{2k+1}/(x;x^2)_{k+1} = odd-part partitions with largest part exactly 2k+1).
 Let D_e(n), D_o(n) = numbers of partitions of n into distinct parts with even / odd largest part, Q(n) = A000009(n),
 f(n) = [x^n]F. By the definition of A143062 (a(n) = A026838(n) - A026837(n), Fine), D_e - D_o = f, so for n >= 1
 A118301(n) = (Q(n) + (-1)^n f(n))/2 and A118302(n) = (Q(n) - (-1)^n f(n))/2.
 On the odd side O1 + O3 = Q (n >= 1, Euler) and O1(x) - O3(x) = Sum_{k>=0} (-1)^k x^{2k+1}/(x;x^2)_{k+1} = B(-x)
 = F(-x) - 1. Hence O1(n) = A118301(n), O3(n) = A118302(n) for n >= 1. QED
 (Combinatorial alternative for this last step: Fine's refinement of Sylvester's bijection — the number of partitions
 of n into distinct parts with largest part k equals the number of partitions of n into odd parts with
 (largest part) + 2*(number of parts) = 2k+1 [I. Pak, Partition bijections, a survey, Ramanujan J. 12 (2006); Fine 1988].
 As #parts == n mod 2 for odd-part partitions, "largest distinct part == n (mod 2)" <=> "largest odd part == 1 (mod 4)".)

E: everything above (both conjectures of A143062, A203568, Lemmas 1-2, A118301, A118302 incl. definitions computed
by brute-force DP) checked to x^399 (code/verify.py, code/verify2.py).
Status: A143062 and A203568 conjectures still stated, no pending edits. A118301 and A118302: PENDING edits by Andrew
Yezhou Wang (Nov 25-26 2026, "proposed") saying "Peter Bala's conjectural generating function is correct" and adding the
odd-part interpretation (largest part == 1 mod 4) and Sum x^(4n+1)/prod_{k<=2n+1}(1-x^(2n-1)) [typo: 2k-1]; no proof of
the odd = distinct step is given there. Our contribution there: the proof (or the reference to Fine's refinement).
Value: the A143062/A203568 identity is a genuine (if classical-flavoured) q-series identity; Lemma 4 + (SYM) is a
3-line proof once Lemmas 1-2 are in place. A203568's "more generally, for positive integer N" family is also proved below,
with an explicit formula for the empirical polynomials P(N,x).

A203568, Bala's "more generally, for positive integer N, we appear to have the identity"
  A(x) = prod_{j=1..N-1} 1/(1 + x^{2j}) * ( P(N,x) + Sum_{n>=1} (-1)^{n+N} x^{2Nn-N}/prod_{k=1..n}(1 + x^{2k-1}) ),
 P(N,x) "a polynomial of degree N^2-N-1, given empirically for N <= 4": PROVED, with the explicit polynomial
  P(N,x) = Sum_{i=1..N-1} (-1)^(i+1) x^i prod_{j=i+1..N-1} (1 + x^{2j})
 (N=2: x; N=3: x - x^2 + x^5; N=4: x - x^2 + x^3 + x^5 + x^7 - x^8 + x^11 — matching Bala's values; degree N^2-N-1 from i = 1).
 Proof. By (SYM) with p = q^2, t = -q^{2N}, x = -q: Sum_{n>=1} (-1)^n q^{2Nn-N}/(-q;q^2)_n = -q^N Sum_j (-q)^j/(-q^{2N};q^2)_{j+1}
 = -q^N (-q^2;q^2)_{N-1} Sum_{i>=N} (-q)^{i-N}/(-q^2;q^2)_i = (-1)^{N+1} (-q^2;q^2)_{N-1} [T - Sum_{i<N} (-q)^i/(-q^2;q^2)_i],
 with T = F by Lemma 4. Inserting this, the claimed identity becomes 1 - F = P/(-q^2;q^2)_{N-1} - F + Sum_{i<N} (-q)^i/(-q^2;q^2)_i, i.e.
 P(N,q) = (-q^2;q^2)_{N-1} - Sum_{i=0}^{N-1} (-q)^i prod_{j=i+1..N-1}(1+q^{2j}); the i = 0 term cancels the first product. QED
 E: N = 1..7 to x^149 (code/a203568N.py).
Ready-to-submit addition (A203568): The identity "more generally, for positive integer N ..." holds with
  P(N,x) = Sum_{i=1..N-1} (-1)^(i+1)*x^i*Product_{j=i+1..N-1} (1 + x^(2j)) (proof: apply Sum_{n>=0} t^n/(y;p)_(n+1) =
  Sum_{n>=0} y^n/(t;p)_(n+1) with p = x^2, t = -x^(2N), y = -x, and use the g.f. Sum_{i>=0} (-x)^i/Product_{k=1..i}(1+x^(2k)) of A143062). - [name], Nov 30 2026

Ready-to-submit, A143062:
  Peter Bala's first conjectural g.f. is correct provided the sum starts at n = 1 (the n = 0 term x^(-1) must be
  omitted). Proof: by the identity Sum_{n>=0} t^n/(x;p)_{n+1} = Sum_{n>=0} x^n/(t;p)_{n+1} (expand both sides with the
  q-binomial theorem) with p = q^2, t = -q^2, x = -q, the sum equals 1 + Sum_{n>=1} (-q)^n/Product_{k=1..n}(1+q^(2k)),
  which is Somos's g.f. above. That g.f. equals Sum_{m>=0} q^(m(2m+1))/Product_{k=1..2m+1}(1+q^k) by the Rogers-Fine
  identity (a=0, base q^2, b=-1, t=-q); finally, with d(m) = q^(m(m-1)/2)/Product_{k=1..m}(1+q^k), Sum_{m>=0} d(m) = 2
  (telescoping) and Sum_{m>=0} (-1)^m d(m) = 2 - 2*A(q) (Rogers-Fine, a -> oo, b = -1, t = 1/q), so the odd-indexed
  d(m) sum to A(q). Bala's second conjectural g.f. follows as well: writing v(j) = 1/Product_{k=1..j}(1+q^(2k)) and
  q^(3n)*v(n) = q^n*(v(n-1) - v(n)), one gets Sum_{n>=0} (-1)^n q^(3n) v(n) = 2 - (1+q)*Sum_{j>=0} (-q)^j v(j). - [name], Nov 30 2026
Ready-to-submit, A203568:
  Peter Bala's conjectural g.f. is correct: it is 1 minus the first conjectural g.f. of A143062 (with the sum from n=1),
  proved there. - [name], Nov 30 2026
Ready-to-submit, A118301 (and mutatis mutandis A118302):
  Proof of Peter Bala's conjecture: grouping the terms of the partial sums in pairs gives
  Sum_{m>=0} x^(4m+1)/Product_{k=1..2m+1}(1-x^(2k-1)), the g.f. of partitions into odd parts with largest part == 1 (mod 4).
  By Fine's refinement of Sylvester's bijection (partitions of n into distinct parts with largest part k <-> partitions
  of n into odd parts with largest part + 2*(number of parts) = 2k+1, see Pak's survey), and since the number of parts
  of an odd-part partition of n is == n (mod 2), the largest distinct part is == n (mod 2) iff the largest odd part is
  == 1 (mod 4). (Alternatively: the difference of the two odd-part counts is given by the first conjectural g.f. of
  A143062 with x -> -x, proved there.) - [name], Nov 30 2026

====================================================================================================
## 3. A053253 — mock theta omega(q)                                    [P, E; difficulty T]
Conjecture (Bala, Nov 18 2024): omega = 1/(1-x) * (1 + Sum_{n>=0} x^{3n+1}/((1-x)(1-x^3)...(1-x^{2n+1}))).
Proof. Start from the entry's g.f. omega = Sum_{k>=0} x^k/(x;x^2)_{k+1} (Fine; listed in the entry). Then
 (1-x)omega - Sum_n x^{3n+1}/(x;x^2)_{n+1} = Sum_n x^n (1 - x - x^{2n+1})/(x;x^2)_{n+1}
 = Sum_n [x^n/(x;x^2)_n - x^{n+1}/(x;x^2)_{n+1}] = 1 (telescoping, x^n/(x;x^2)_n = x^n(1-x^{2n+1})/(x;x^2)_{n+1}). QED
E: to x^399. Status: still conjectural, no pending edit.
Ready-to-submit: Peter Bala's conjectural g.f. is correct: (1-x)*Sum_{k>=0} x^k/((1-x)(1-x^3)...(1-x^(2k+1))) minus
  Sum_{n>=0} x^(3n+1)/((1-x)...(1-x^(2n+1))) telescopes to 1, since its n-th term is
  x^n/((1-x)...(1-x^(2n-1))) - x^(n+1)/((1-x)...(1-x^(2n+1))). - [name], Nov 30 2026

====================================================================================================
## 4. A113411 — Lambert series                                         [P, E; difficulty T]
a(n) = Sum_{d | 2n+1} chi(d), chi(d) = +1 if d == 1,3 (mod 8), -1 if d == 5,7 (mod 8) (definition).
Conjectures (Bala, Jan 07 2021):
 (i) A(x) = Sum_{n>=0} (-1)^{n(n-1)/2} x^n/(1 - x^{2n+1});
 (ii) A(x) = Sum_{n in Z} (-1)^n x^{2n}/(1 - x^{4n+1});  (iii) A(x) = Sum_{n in Z} (-1)^n x^{2n+1}/(1 - x^{4n+3}).
Proof. (i) Sum_{n,m>=0} (-1)^{n(n-1)/2} x^{n + m(2n+1)}: the exponent N satisfies 2N+1 = (2n+1)(2m+1), and
 (-1)^{n(n-1)/2} = +1, +1, -1, -1 for n == 0,1,2,3 (mod 4), i.e. d = 2n+1 == 1,3,5,7 (mod 8): it is chi(d).
 (ii) For n >= 0: Sum_m (-1)^n x^{2n + m(4n+1)}, 2N+1 = (4n+1)(2m+1), d = 4n+1, sign (-1)^n = chi(d).
 For n = -k <= -1: 1/(1 - x^{-(4k-1)}) = -Sum_{m>=1} x^{m(4k-1)}, giving -(-1)^k x^{-2k + m(4k-1)}, 2N+1 = (4k-1)(2m-1),
 d = 4k-1 == 3 (mod 4), sign -(-1)^k = chi(d). Every factorization 2N+1 = d*e (d == 1 or 3 mod 4) appears once.
 (iii) identical with d = 4n+3 (n >= 0) and d = 4k-3 (n = -k). QED
E: to x^399. Status: still conjectural, no pending edit.
Ready-to-submit: Peter Bala's conjectural g.f.s are correct: expanding 1/(1-x^(2n+1)) (resp. 1/(1-x^(4n+1)),
  1/(1-x^(4n+3)), using 1/(1-x^(-k)) = -Sum_{m>=1} x^(mk) for negative n) shows that the coefficient of x^N is
  Sum_{d | 2N+1} (-2/d), where the sign of the term indexed by n is exactly the Kronecker symbol (-2/d) of d = 2n+1
  (resp. d = |4n+1|, |4n+3|); this is the definition. - [name], Nov 30 2026

====================================================================================================
## 5. A033686 — sigma(3n+2)/3                                        [P, E; difficulty T]
Conjecture (Bala, Jan 07 2021): A(x) = Sum_{n in Z} x^n/(1 - x^{3n+2})^2 = Sum_{n in Z} x^{5n+1}/(1 - x^{3n+1})^2.
Proof. Use 1/(1-y)^2 = Sum_{m>=0}(m+1)y^m and, for e > 0, 1/(1 - x^{-e})^2 = Sum_{m>=0}(m+1) x^{e(m+2)}.
 First sum: n >= 0 gives coefficient m+1 at N with 3N+2 = (3n+2)(3m+1); n = -k <= -1 (e = 3k-2) gives m+1 at N with
 3N+2 = (3k-2)(3m+5) = (3k-2)(3M-1), M = m+2, weight M-1. So [x^N]A = Sum_{e | 3N+2, e == 1 (3)} (e+2)/3 +
 Sum_{e | 3N+2, e == 2 (3)} (e-2)/3 (M = 1 has weight 0). Since 3N+2 == 2 (mod 3), e -> (3N+2)/e swaps the two classes,
 so they have equally many members and the total is sigma(3N+2)/3.
 Second sum: n >= 0 gives weight (e-2)/3 for 3N+2 = (3n+1)e, e = 3m+5; n = -k gives weight (e+2)/3 for e = 3m+1 with
 3N+2 = (3k-1)e: the same total. QED
E: to x^399 (also Bala's proven Sum x^(2n)/(1-x^(3n+1))^2). Status: still conjectural, no pending edit.
Ready-to-submit: Peter Bala's conjectural g.f.s are correct: expanding 1/(1-x^k)^2 = Sum (m+1) x^(mk) (and
  1/(1-x^(-k))^2 = Sum (m+1) x^((m+2)k) for k > 0), the coefficient of x^N in either sum is
  Sum_{e | 3N+2, e == 1 (mod 3)} (e+2)/3 + Sum_{e | 3N+2, e == 2 (mod 3)} (e-2)/3 = sigma(3N+2)/3, because d -> (3N+2)/d
  exchanges the divisors == 1 and == 2 (mod 3). - [name], Nov 30 2026

====================================================================================================
## 6. A292042 — Re((ix;x)_oo)                                         [P, E; difficulty T]
Conjecture (Bala, Jan 15 2021): A(x) = (1/2) Sum_{n>=0} (-x)^{n(n-1)/2}/(x;x)_n.
Proof. (-1)^{n(n-1)/2} = Re((1-i) i^n). By Euler, Sum_n x^{n(n-1)/2} z^n/(x;x)_n = (-z;x)_oo. Hence
 (1/2) Sum (-x)^{n(n-1)/2}/(x;x)_n = (1/2) Re((1-i)(-i;x)_oo) = (1/2) Re((1-i)(1+i)(-ix;x)_oo) = Re((-ix;x)_oo)
 = Re((ix;x)_oo) (complex conjugation, real coefficients). QED
E: to x^399. Status: still conjectural, no pending edit.
Ready-to-submit: Peter Bala's conjectural g.f. is correct: (-1)^(n(n-1)/2) = Re((1-i)*i^n), so by Euler's identity
  Sum_{n>=0} x^(n(n-1)/2) z^n/Product_{k=1..n}(1-x^k) = (-z;x)_inf the sum equals (1/2)*Re((1-i)*(-i;x)_inf)
  = (1/2)*Re((1-i)(1+i)*(-i*x;x)_inf) = Re((-i*x;x)_inf) = Re((i*x;x)_inf). - [name], Nov 30 2026

====================================================================================================
## 7. Fishburn-type entries: A158691, A289313, A179525, A158690, A138265, A207569, A215066

Notation: for a sequence u_n with u_n -> 0 x-adically,  Sum (-1)^n u_n = Sum_{m>=0} (u_{2m} - u_{2m+1}).

7a. A158691 [P, E; T]. g.f. F = Sum_n prod_{i<=n}(1/(1-x)^i - 1) = Sum_n (-1)^n (p;p)_n, p := 1/(1-x) (established).
 Conjecture (Bala, May 16 2017): F = Sum_{n>=0} (1-x)^{-(n+1)(2n+1)} prod_{i=1..2n}((1-x)^i - 1).
 Proof. With u_m = (p;p)_m (so u_m - u_{m+1} = p^{m+1} u_m): (1-x)^{-(n+1)(2n+1)} prod_{i<=2n}((1-x)^i - 1)
 = p^{(n+1)(2n+1)} prod_{i<=2n} (p^{-i} - 1) = p^{(n+1)(2n+1) - n(2n+1)} (p;p)_{2n} = p^{2n+1} u_{2n} = u_{2n} - u_{2n+1}.
 Summing over n gives Sum (-1)^m u_m = F. QED
 Ready-to-submit: Peter Bala's conjectural g.f. is correct: with p = 1/(1-x) and u(m) = Product_{i=1..m}(1-p^i), the n-th
 term equals p^(2n+1)*u(2n) = u(2n) - u(2n+1), and Sum_{m>=0} (-1)^m u(m) is the g.f. Sum_{n>=0} Product_{i=1..n} (1/(1-x)^i - 1). - [name], Nov 30 2026
 (The same computation also proves Bala's g.f. "1/2*(1 + Sum_n p^((n+1)(n+2)/2) prod(1-(1-x)^i))", whose terms are
 (-1)^m(u_m - u_{m+1}).)

7b. A289313 [P, E; T]. Conjecture = the A158691 conjecture with 1-x replaced by (1-x)/(1+x); the entry's g.f.
 Sum prod (((1+x)/(1-x))^i - 1) is F(2x/(1+x)). Substituting x -> 2x/(1+x) in 7a proves it. QED
 Ready-to-submit: Peter Bala's conjectural g.f. is correct: it is obtained from the (now proved) conjectural g.f. of
 A158691 by the substitution x -> 2x/(1+x), which maps 1-x to (1-x)/(1+x). - [name], Nov 30 2026

7c. A179525 [P, E; T for (b), M (via literature) for (a)]. g.f. A = Sum prod_{k<=n}((1+x)^k - 1) = Sum (-1)^n (q;q)_n, q = 1+x.
 (b) Conjecture: A = Sum_{n>=0} (1+x)^{2n+1} prod_{k=1..2n}(1 - (1+x)^k). Proof: the n-th term is q^{2n+1}(q;q)_{2n}
 = u_{2n} - u_{2n+1} with u_m = (q;q)_m; sum = Sum (-1)^m u_m = A. QED
 This also proves the conjectural g.f. in A158690: G(exp(t)) with G(q) = Sum q^(2n+1) prod_{k<=2n}(1-q^k), because
 A158690's e.g.f. is A(exp(t)-1) (cf. A179525: "Bala's identity", Andrews-Jelinek / Bringmann-Li-Rhoades).
 (a) Conjecture: A = Sum_{n>=0} (1+x)^{-(n+1)} prod_{k=1..n}(1 - (1+x)^{-2k}) = Sum p^{n+1}(p^2;p^2)_n, p = 1/(1+x).
 Proof: Andrews & Jelinek [On q-series identities related to interval orders, European J. Combin. 39 (2014) 178-187,
 arXiv:1309.6669, Thm 2.1 with x = y] proved, in Q[[y]] with q = 1-y:  Sum (-1)^n (1/q;1/q)_n = Sum (q;q^2)_n = Sum q^{n+1}(q^2;q^2)_n
 (G1 = G3; the right one is the "third formula" quoted in A158691). Substitute y -> x/(1+x) (q -> p = 1/(1+x)):
 Sum (-1)^n(1+x;1+x)_n = A (left side) equals Sum p^{n+1}(p^2;p^2)_n. QED
 Ready-to-submit (A179525): Both conjectural g.f.s of Peter Bala are correct. With q = 1+x and u(m) = Product_{k=1..m}(1-q^k),
 the n-th term of the second one is q^(2n+1)*u(2n) = u(2n) - u(2n+1), and Sum_{m>=0} (-1)^m u(m) is the g.f. The first one
 is the identity Sum_{n>=0} (q;q^2)_n = Sum_{n>=0} q^(n+1) (q^2;q^2)_n (Andrews and Jelinek, Theorem 2.1 with x = y) after
 the substitution q -> 1/(1+x), combined with the first identity of that theorem. - [name], Nov 30 2026
 Ready-to-submit (A158690): Peter Bala's conjectural g.f. G(exp(t)) is correct: see A179525 (the n-th term of G is
 u(2n) - u(2n+1) with u(m) = Product_{k=1..m}(1-q^k)). - [name], Nov 30 2026

7d. A138265 [P, E; T]. g.f. = Sum (q;q)_n, q = 1/(1+x) (established). Conjecture (Bala, Aug 21 2023):
 1 + Sum_{n>=0} n/(1+x)^{n+1} prod_{i<=n}(1 - 1/(1+x)^i) = 1 + Sum n q^{n+1}(q;q)_n.
 Proof: n q^{n+1}(q;q)_n = n(u_n - u_{n+1}), u_n = (q;q)_n; Sum_{n=0}^{N} n(u_n - u_{n+1}) = Sum_{n=1}^{N} u_n - N u_{N+1}
 -> Sum_{n>=1} u_n since u_{N+1} = O(x^{N+1}). So the conjectured series equals 1 + Sum_{n>=1} u_n = Sum_{n>=0} u_n. QED
 Ready-to-submit: Peter Bala's conjectural g.f. is correct: with q = 1/(1+x) and u(n) = Product_{i=1..n}(1-q^i), the n-th
 term is n*q^(n+1)*u(n) = n*(u(n) - u(n+1)); summation by parts gives Sum_{n>=1} u(n), and 1 + Sum_{n>=1} u(n) is the g.f.
 - [name], Nov 30 2026

7e. A207569 and A215066 [P, E; difficulty N- (needs the Andrews-Jelinek G1 = G2 identity at a non-standard point)].
 A207569: g.f. G = Sum_n prod_{k<=n}((1+x)^{2k-1} - 1) = Sum_n (-1)^n (q;q^2)_n, q = 1+x; put p = 1/q.
 Conjectures (Bala, Dec 04 2020 / Jan 29 2021):
  (a) G = Sum_{n>=0} (-1)^n prod_{k=1..n}(1 + (-1/(1+x))^k) = Sum (-1)^n (p;-p)_n;
  (b) G = Sum_{n>=0} (-1)^n (1+x)^{n+1} prod_{k=1..n}(1 + (-1)^k (1+x)^k)^2 = Sum (-1)^n q^{n+1} (q;-q)_n^2;
  (c) G = (1/2)(1 + Sum_{n>=0} (1+x)^{-(n+1)} prod_{k=1..n}(1 + (-1)^k/(1+x)^k)) = (1/2)(1 + Sum p^{n+1}(p;-p)_n).
 A215066 (Bala, Jan 28 2021): e.g.f. Sum prod (exp((2k-1)t) - 1) = Sum_{n>=0} (-1)^n prod_{k=1..n}(1 + (-1)^k exp(-kt)).
 (Note (p;-p)_n = prod_{k=1..n}(1 + (-p)^k), (q;-q)_n = prod_{k=1..n}(1 + (-q)^k).)

 Key Lemma (Andrews-Jelinek, op. cit., Prop. 2.3 / Thm 2.1 "G1 = G2"; we give a self-contained proof valid in any
 completion). Let R be a commutative ring complete for a topology in which P, Q are units and (P;Q)_n -> 0 (n -> oo).
 Then for r in R:   Sum_{n>=0} r^n (1/P;1/Q)_n = Sum_{n>=0} P Q^n (P;Q)_n (rQ;Q)_n.
 Proof. Work first with indeterminates P, Q, r. (1/P;1/Q)_n = (-1)^n P^{-n} Q^{-n(n-1)/2} (P;Q)_n, so both sides have
 terms divisible by (P;Q)_n and both converge in R. Let D_N = Sum_{n<=N} [r^n (1/P;1/Q)_n - P Q^n (P;Q)_n (rQ;Q)_n],
 a Laurent polynomial in P (polynomial after multiplying by P^N) with coefficients in Z[Q^{+-1}, r].
 Claim: D_N vanishes at P = Q^{-k} for k = 0..N. At P = Q^{-k}, all terms with n > k vanish on both sides
 ((Q^k;Q^{-1})_n = 0 = (Q^{-k};Q)_n), so the claim is the terminating identity
  (T_k)  Sum_{n=0..k} r^n (Q^k;Q^{-1})_n = Sum_{n=0..k} Q^{n-k} (Q^{-k};Q)_n (rQ;Q)_n.
 Given the claim, D_N is divisible by prod_{k=0..N}(1 - P Q^k) = (P;Q)_{N+1}, whose leading coefficient in P is
 +-Q^{N(N+1)/2}; so D_N = (P;Q)_{N+1} C_N with C_N in Z[P^{+-1}, Q^{+-1}, r]. Specialising into R, D_N -> 0. QED (given T_k)
 Proof of (T_k). Put s = 1/Q. Using (Q^k;Q^{-1})_n = (Q;Q)_k/(Q;Q)_{k-n}, (Q^{-k};Q)_n = (-1)^n Q^{-kn+n(n-1)/2}(Q;Q)_k/(Q;Q)_{k-n},
 divide by (Q;Q)_k and multiply by z^k; summing over k in Q(s,r)[[z]] with E(z) := Sum_m z^m/(Q;Q)_m
 = Sum_m (-z)^m s^{m(m+1)/2}/(s;s)_m (which satisfies E(z) = (1 - zs) E(zs), hence E(z) = (zs;s)_{n+1} E(z s^{n+1})):
   LHS: Sum_k z^k Sum_{n<=k} r^n/(Q;Q)_{k-n} = E(z)/(1 - rz).
   RHS: with k = n+m the exponent n-k-kn+n(n-1)/2 equals -n(n+1)/2 - m(n+1), so
   Sum_n (-1)^n z^n Q^{-n(n+1)/2} (rQ;Q)_n E(z s^{n+1}) = E(z) Sum_n (rz)^n (s/r;s)_n/(zs;s)_{n+1}
   (using (rQ;Q)_n = (-r)^n s^{-n(n+1)/2} (s/r;s)_n).
 Expanding 1/(zs;s)_{n+1} = Sum_m [n+m, m]_s (zs)^m, the coefficient of z^N in the last sum is
   Sum_{n=0..N} [N, n]_s s^{N-n} prod_{j=1..n}(r - s^j) = s^N Sum_n [N,n]_s prod_{j=0..n-1}(r/s - s^j) = s^N (r/s)^N = r^N
 by the q-Newton expansion X^N = Sum_n [N,n]_s prod_{j<n}(X - s^j) (induction on N using
 [N+1,n]_s = [N,n-1]_s + s^n [N,n]_s and X prod_{j<n}(X - s^j) = prod_{j<=n}(X - s^j) + s^n prod_{j<n}(X - s^j)).
 So RHS = E(z)/(1 - rz) = LHS for every coefficient z^k. QED
 (E: (T_k) for k <= 6 and the divisibility of D_N for N <= 6 checked symbolically, code/tk.py.)

 Proof of (a). Apply the Key Lemma in Q[[x]] with P = p, Q = p^2, r = -1 ((p;p^2)_n = O(x^n)):
  Sum (-1)^n (q;q^2)_n = Sum p^{2n+1} (p;p^2)_n (-p^2;p^2)_n.
 On the other hand (p;-p)_{2m} = (p;p^2)_m (-p^2;p^2)_m and (p;-p)_{2m+1} = (1 - p^{2m+1})(p;-p)_{2m}, so pairing terms,
  Sum (-1)^n (p;-p)_n = Sum_m [(p;-p)_{2m} - (p;-p)_{2m+1}] = Sum_m p^{2m+1} (p;p^2)_m (-p^2;p^2)_m.  Hence G = (a). QED
 Proof of (b). Key Lemma in Q[[x]] with P = q, Q = -q, r = -1 (now (q;-q)_n = prod_{j<=n}(1+(-q)^j) = O(x^{ceil(n/2)})):
  (1/P;1/Q)_n = (p;-p)_n and P Q^n (P;Q)_n (rQ;Q)_n = (-1)^n q^{n+1} (q;-q)_n^2, so (a) = (b). QED
 Proof of (c). With v_n = (p;-p)_n: v_{n+1} - v_n = (-p)^{n+1} v_n, so p^{n+1} v_n = (-1)^{n+1}(v_{n+1} - v_n) and
  Sum_n p^{n+1} v_n = Sum_n (-1)^{n+1} v_{n+1} + Sum_n (-1)^n v_n = 2 Sum_n (-1)^n v_n - 1, i.e. (c) <=> (a). QED
 A215066: its e.g.f. is the A207569 g.f. at x = exp(t) - 1 (q = e^t, p = e^{-t}); (a) gives Bala's formula. QED
 E: (a), (b), (c) to x^89 (code/verify2.py); A215066 to t^21 (code/verify3.py); Key Lemma instances to x^39 (code/a207569.py).
 Status: all four conjectures still stated; no pending edits. Andrews-Jelinek (2014) remark that their identities
 "are valid at other roots of unity" via a "straightforward adaptation" but do not write it; (b) needs the point
 (P,Q) -> (1,-1), and (a) needs the specialisation (P,Q) = (p,p^2) — both covered by the Key Lemma.
 Ready-to-submit (A207569): All three conjectural g.f.s of Peter Bala are correct. Let q = 1+x, p = 1/q. By the identity
  Sum_{n>=0} r^n (1/P;1/Q)_n = Sum_{n>=0} P*Q^n*(P;Q)_n*(r*Q;Q)_n (Andrews and Jelinek, Prop. 2.3 and Thm. 2.1; it holds
  whenever (P;Q)_n -> 0, because the difference of the N-th partial sums is divisible by (P;Q)_(N+1)) with P = p, Q = p^2,
  r = -1, the g.f. Sum (-1)^n (q;q^2)_n equals Sum p^(2n+1) (p;p^2)_n (-p^2;p^2)_n, which is the first conjectural g.f. after
  grouping its terms in pairs. With P = q, Q = -q, r = -1 the same identity gives the equality of the first and the second
  conjectural g.f.s. The third one equals the first one by telescoping. - [name], Nov 30 2026
 Ready-to-submit (A215066): Peter Bala's conjectural g.f. is correct: the e.g.f. is the g.f. of A207569 evaluated at
  x = exp(t) - 1, and the conjecture is the first conjectural g.f. of A207569 (proved there) under the same substitution. - [name], Nov 30 2026

====================================================================================================
## 8. A097042 and A376628 / A053254 (third-order mock theta nu)          [P, E; T]
8a. A097042: a(0) = 1, a(n) = 2*A026832(n) (n >= 1) (entry comment, Fine; E: (1+4J)/theta = 1 + 2L to x^299).
 Conjecture (Bala, Feb 19 2021): 1 + 2 Sum_{n>=1} q^{n(n+1)/2}/((1+q^n)(q;q)_n).
 Proof: a partition into n distinct parts is (n, n-1, ..., 1) + mu with mu having at most n parts; its smallest part is
 1 + (number of parts of the conjugate mu' equal to n). So q^{n(n+1)/2}/((q;q)_{n-1}(1-q^{2n})) = q^{n(n+1)/2}/((1+q^n)(q;q)_n)
 is the g.f. of partitions into n distinct parts with odd smallest part. Summing over n gives A026832. QED
 (This is the same series as Jovovic's g.f. in A026832.)
 Ready-to-submit: Peter Bala's conjectural g.f. is correct: q^(n(n+1)/2)/((1+q^n)*Product_{k=1..n}(1-q^k)) =
  q^(n(n+1)/2)/(Product_{k=1..n-1}(1-q^k)*(1-q^(2n))) counts partitions into n distinct parts whose smallest part is odd
  (staircase plus a partition with parts <= n, in which n occurs an even number of times), so the sum is 1 + 2*Sum A026832(n) q^n. - [name], Nov 30 2026
8b. A376628 (g.f. A = Sum_k q^{k(k+1)}/(q;q^2)_k). Conjectures (Bala, Jan 03 2025): (i) A = (1 + q nu(-q))/(1+q);
 (ii) A = 1 + Sum_{k>=0} q^{k+2} prod_{j=1..k}(1 + q^{2j+1}).  A053254 (Bala, same date): a(n) = (-1)^n (A376628(n) + A376628(n+1)), i.e. (i).
 Proof of (i): nu(-q) = Sum q^{n(n+1)}/(q;q^2)_{n+1}. (1+q)A - 1 - q nu(-q) = Sum_k q^{k(k+1)}(1 - q^{2k+1} - q^{2k+2})/(q;q^2)_{k+1} - 1
 = Sum_k [q^{k(k+1)}/(q;q^2)_k - q^{(k+1)(k+2)}/(q;q^2)_{k+1}] - 1 = 0 (telescoping).
 Proof of (ii): nu(-q) = Sum_{n>=0} q^n (-q;q^2)_n: expand (-q;q^2)_n = Sum_k [n,k]_{q^2} q^{k^2} (q-binomial theorem) and use
 Sum_{n>=k} [n,k]_{q^2} q^n = q^k/(q;q^2)_{k+1}; this gives Sum_k q^{k^2+k}/(q;q^2)_{k+1} (= Andrews' Example 6, cited in A053254).
 Then (1 + q nu(-q))/(1+q) = 1 + Sum_{n>=1} q^{n+1}(-q;q^2)_n/(1+q) = 1 + Sum_{k>=0} q^{k+2}(-q^3;q^2)_k. QED
 E: to x^299 / x^199. Status: still conjectural in A097042, A376628, A053254; no pending edits.
 Ready-to-submit (A376628): Both conjectures of Peter Bala are correct. (1+q)*A(q) - 1 - q*nu(-q) telescopes to 0, since
  q^(k(k+1))*(1 - q^(2k+1) - q^(2k+2))/((1-q)(1-q^3)...(1-q^(2k+1))) = q^(k(k+1))/((1-q)...(1-q^(2k-1))) - q^((k+1)(k+2))/((1-q)...(1-q^(2k+1))).
  The second formula then follows from nu(-q) = Sum_{n>=0} q^n*(1+q)(1+q^3)...(1+q^(2n-1)) (see A053254). - [name], Nov 30 2026
 Ready-to-submit (A053254): The conjecture of Peter Bala is correct; see A376628. - [name], Nov 30 2026

====================================================================================================
## 9. A163945, A171814 — algebraic bivariate g.f.s                      [P, E; T]
A163945: T(n,k) = (-1)^{n-k} C(n,k) (2k+1)!/k!^2. Conjecture (Bala, Nov 10 2013): sqrt(1+t)/(1+(1-4x)t)^{3/2}.
 Proof: Sum_{n,k} C(n,k)(-1)^{n-k} c_k x^k t^n = Sum_k c_k (xt)^k/(1+t)^{k+1} = C(xt/(1+t))/(1+t) with
 C(u) = Sum (2k+1) C(2k,k) u^k = (1+2u d/du)(1-4u)^{-1/2} = (1-4u)^{-3/2}; and (1 - 4xt/(1+t))^{-3/2}/(1+t) = sqrt(1+t)/(1+t-4xt)^{3/2}. QED
A171814: T(n,k) = C(n,k) C(2(n-k)+1, n-k). Conjecture (Bala, Nov 10 2013): (1/(2t))(sqrt((1-xt)/(1-(4+x)t)) - 1).
 Proof: Sum_{n,k} C(n,k) b_{n-k} x^k t^n = (1/(1-xt)) B(t/(1-xt)), B(u) = Sum C(2m+1,m) u^m = ((1-4u)^{-1/2} - 1)/(2u). QED
E: 25 rows each (code/verify3.py). Status: still conjectural, no pending edits. Value: trivial.
Ready-to-submit (A163945): Peter Bala's conjectural g.f. is correct: Sum_{n,k} T(n,k) x^k t^n = (1/(1+t))*C(x*t/(1+t)) where
 C(u) = Sum_k (2k+1)!/k!^2 u^k = (1-4u)^(-3/2). - [name], Nov 30 2026
Ready-to-submit (A171814): Peter Bala's conjectural g.f. is correct: Sum_{n,k} T(n,k) x^k t^n = (1/(1-x*t))*B(t/(1-x*t)) where
 B(u) = Sum_m binomial(2m+1,m) u^m = (1/sqrt(1-4u) - 1)/(2u). - [name], Nov 30 2026

====================================================================================================
## 10. Fishburn numbers A022493 and rigid interval posets A194530          [P, E; T and M]
10a. A022493 (Bala, Dec 17 2021), q := 1-x, u_n := (q;q)_n (Zagier: g.f. A = Sum_n u_n):
 (i) A(x) = Sum_{n>=1} n q^n u_{n-1};  (ii) x A(x) = 1 - Sum_{n>=1} n q^{2n+1} u_{n-1}.
 Proof (i): q^n u_{n-1} = u_{n-1} - u_n; Sum_{n=1}^{N} n(u_{n-1} - u_n) = Sum_{n=0}^{N-1} u_n - N u_N -> A (u_N = O(x^N)).
 Proof (ii): (ii) <=> Sum_{n>=1} u_{n-1}((1-q) + n q^{2n+1}) = 1. With W_n := (1 + (q-1)n + n q^{n+1}) u_n one checks
 W_{n-1} - W_n = u_{n-1}[(1-q) + n q^{2n+1}] (expand using u_n = (1-q^n) u_{n-1}); the sum telescopes to W_0 = 1. QED
 E: to x^59 (code/verify4.py). Status: still conjectural (last edit Nov 27 2026 only added a link), no pending edit.
 Ready-to-submit: Both conjectural g.f.s of Peter Bala are correct. With q = 1-x and u(n) = Product_{k=1..n}(1-q^k):
  (i) n*q^n*u(n-1) = n*(u(n-1) - u(n)), and summation by parts gives Sum_{n>=0} u(n);
  (ii) is equivalent to Sum_{n>=1} u(n-1)*(1 - q + n*q^(2n+1)) = 1, which telescopes:
  u(n-1)*(1 - q + n*q^(2n+1)) = W(n-1) - W(n) with W(n) = (1 - (1-q)*n + n*q^(n+1))*u(n), W(0) = 1. - [name], Nov 30 2026

10b. A194530: a(n) = [y^n z^2] W(y,z), W = z + z(W(y, y+z+yz) - W(y,z)) (Khamis). Conjectures (Bala, Aug 21 2023), q := 1/(1+x):
 (1) A = Sum_n n (q;q)_n;  (2) A = (1/2) Sum_n n(n+1) q^{n+1} (q;q)_n.
 Proof. Put s = 1/(1+z), q = 1/(1+y). Since s(y+z+yz) = qs, the equation reads V(s) = (1-s)(1 + V(qs)) for V(s) := W;
 its unique formal solution (coefficients are determined degree by degree) is V = Sum_{k>=0} (s;q)_{k+1} = Sum_{n>=0}(s;q)_n - 1
 (convergent: each factor 1 - s q^j is O(y,z)). By the identity F1 = F3 of Andrews-Jelinek (op. cit., Thm 2.1, eq. (6),
 "previously proven by the combined results of Kitaev-Remmel, Levande, Yan and Zagier"):
   Sum_n (P;Q)_n = Sum_n (Q/P)^{n+1} (Q;Q)_n   as power series in 1-P, 1-Q,
 with P = s, Q = q we get W = Sum_{n>=0} q^{n+1} (1+z)^{n+1} (q;q)_n - 1, hence for every m >= 1
   [z^m] W = Sum_{n>=0} binomial(n+1, m) q^{n+1} (q;q)_n.
 m = 2 is (2). (1) <=> (2): with u_n = (q;q)_n, q^{n+1}u_n = u_n - u_{n+1}, and Sum (n(n+1)/2)(u_n - u_{n+1}) = Sum n u_n. QED
 (m = 1 gives Sum (n+1)(u_n - u_{n+1}) = Sum u_n, the g.f. of A138265, consistent with that entry.)
 E: (1), (2) vs data to x^59. Status: still conjectural, no pending edit. Difficulty M (needs the published F1 = F3).
 Ready-to-submit: Both conjectural g.f.s of Peter Bala are correct. With s = 1/(1+z) and q = 1/(1+y) the functional equation
  becomes V(s) = (1-s)*(1+V(q*s)), so W(y,z) = Sum_{n>=1} Product_{j=0..n-1} (1 - s*q^j). By the identity
  Sum_{n>=0} (P;Q)_n = Sum_{n>=0} (Q/P)^(n+1)*(Q;Q)_n (Andrews and Jelinek, Theorem 2.1) with P = s, Q = q, this is
  Sum_{n>=0} (q*(1+z))^(n+1)*(q;q)_n - 1, so [z^m] W(y,z) = Sum_{n>=0} binomial(n+1,m)*q^(n+1)*(q;q)_n; m = 2 gives the second
  formula, and summation by parts (q^(n+1)*(q;q)_n = (q;q)_n - (q;q)_(n+1)) gives the first. - [name], Nov 30 2026

====================================================================================================
## 11. Parallelogram polyominoes and skew partitions: A006958 (Hanna's CF) and A225114 (Kurkov's CF)   [P, E; M]
A006958 (formula of P. D. Hanna, May 14 2005, stated without proof or reference):
  1 + A(q) = 1/(1 - q/(1 - q/(1 - q^2/(1 - q^2/(1 - q^3/(1 - q^3/(1 - ...))))))).
A225114 (conjecture, M. Kurkov, Sep 03 2024): g.f. = 1/(2 - K) where K is the same continued fraction.
Proof.
 Step 1 (S-fraction = ratio of q-series). For j, k >= 0 let T(j,k) := Sum_{m>=0} (-1)^m q^{m(m+1)/2 + km}/((q;q)_m (q;q)_{m+j}) (in 1 + qZ[[q]]).
  Directly from the definitions (term-by-term, shifting m -> m+1 in (A)):
   (A) T(j,k) - T(j,k-1) = q^k T(j+1,k),     (B) T(j+1,k) - T(j,k) = q^{j+1} T(j+1,k+1).
  Put h_{2j} = T(j,j), h_{2j+1} = T(j,j+1). (A) with k = j+1 and (B) with k = j+1 give h_i = h_{i+1} - lambda_{i+1} h_{i+2}
  with lambda_{2j+1} = lambda_{2j+2} = q^{j+1}. Hence rho_i := h_{i+1}/h_i satisfies rho_i = 1/(1 - lambda_{i+1} rho_{i+1}), and since
  val(lambda_1...lambda_m) -> oo the continued fraction converges q-adically to rho_0 = T(0,1)/T(0,0):
   K = T(0,1)/T(0,0) = 1 + J1/J0,  J0 := T(0,0) = Sum (-1)^n q^{n(n+1)/2}/(q;q)_n^2,  J1 := q T(1,1) = Sum_{n>=1}(-1)^{n-1} q^{n(n+1)/2}/((q;q)_{n-1}(q;q)_n).
  (This also proves Bala's formula 1 + A = N/D in A006958, N = T(0,1), D = T(0,0).)
 Step 2 (J1/J0 = area g.f. H(q) of parallelogram polyominoes; classical: Klarner-Rivest 1974, Bousquet-Melou-Viennot 1992,
  Flajolet-Sedgewick, Analytic Combinatorics p. 661 — short self-contained derivation, Temperley's method):
  a parallelogram polyomino is a composition (c_1..c_m) of its area into column heights together with overlaps
  o_i in {1..min(c_i, c_{i+1})}, so H = Sum_{compositions} prod_i min(c_i, c_{i+1}). Let P(s) = Sum p_b(q) s^b mark the height b
  of the last column. Using Sum_{c>=1} min(b,c) y^c = y(1-y^b)/(1-y)^2:
   P(s) = A(s) + B(s)(P(1) - P(sq)),  A(s) = sq/(1-sq),  B(s) = sq/(1-sq)^2.
  Iterating (q-adically convergent) and setting s = 1, with beta_k := prod_{i<k} B(q^i) = q^{k(k+1)/2}/(q;q)_k^2:
   P(1) * Sum_{k>=0} (-1)^k beta_k = Sum_{k>=0} (-1)^k beta_k A(q^k),  i.e.  H = P(1) = J1/J0.
 Step 3 (A225114). A skew shape lambda/mu with no empty rows or columns is determined by its row lengths (a composition
  (c_1..c_m) of n) and the overlaps o_i = lambda_{i+1} - mu_i in {0..min(c_i, c_{i+1})} (o_i < 0 would create an empty column;
  mu_m = 0 since column 1 is nonempty). So a(n) = Sum_{compositions} prod (min(c_i,c_{i+1}) + 1) (this is Arndt's program).
  Expanding the product, positions with o_i = 0 cut the composition into blocks each counted by H, so the g.f. is 1/(1 - H)
  = 1/(2 - K) by Steps 1-2. QED
 E: K - 1 = H and Kurkov's formula to q^69 (code/a225114.py); relations (A), (B) checked.
 Status: A225114 conjecture still stated (no pending edit); A006958's CF is stated as a formula with no proof/reference.
 Ready-to-submit (A225114): Mikhail Kurkov's conjectured g.f. is correct. A skew diagram without empty rows and columns is
  a composition of n (row lengths) together with overlaps 0 <= o_i <= min(c_i, c_(i+1)) between consecutive rows; cutting at
  the zero overlaps gives g.f. 1/(1 - H(x)) where H(x) = Sum_{compositions} Product min(c_i, c_(i+1)) is the g.f. of A006958
  (parallelogram polyominoes), and 1 + H(x) is the continued fraction 1/(1 - x/(1 - x/(1 - x^2/(1 - x^2/(1 - ...))))) (see A006958). - [name], Nov 30 2026
 Ready-to-submit (A006958): Proof of Paul D. Hanna's continued fraction: let T(j,k) = Sum_{m>=0} (-1)^m q^(m(m+1)/2+k*m)/((q;q)_m*(q;q)_(m+j)).
  Then T(j,k) - T(j,k-1) = q^k*T(j+1,k) and T(j+1,k) - T(j,k) = q^(j+1)*T(j+1,k+1), so h(2j) = T(j,j), h(2j+1) = T(j,j+1)
  satisfy h(i) = h(i+1) - c(i+1)*h(i+2) with c = q, q, q^2, q^2, q^3, q^3, ..., whence the continued fraction equals
  T(0,1)/T(0,0) = 1 + J1(q)/J0(q), the classical ratio for parallelogram polyominoes (see Flajolet-Sedgewick, p. 661; Bala's N/D above). - [name], Nov 30 2026

====================================================================================================
## 12. Other trivial ones found in the wider search                    [P, E; all T]
12a. A390208 / A389343 (colored partitions, conjectures by the authors, Nov/Dec 2025): with omega = exp(2 pi i/3),
 Sum over {0,1,2}-colored partitions of omega^{(sum of colors)} x^{|.|} = prod_j 1/((1-x^j)(1-omega x^j)(1-omega^2 x^j)) = prod_j 1/(1-x^{3j});
 roots-of-unity filter: #(sum == r mod 3) = (1/3)(P(x)^3 + (omega^{-r} + omega^{-2r}) P(x^3)) = (1/3)(P^3 + 2P(x^3)) for r = 0,
 (1/3)(P^3 - P(x^3)) for r = 1, 2. QED  (E: brute force to n = 39.)
 Ready-to-submit: The conjectured g.f. is correct: weighting each colored partition by w^(sum of colors), w = exp(2*Pi*i/3),
  gives Product_j 1/((1-x^j)(1-w*x^j)(1-w^2*x^j)) = Product_j 1/(1-x^(3j)); the roots-of-unity filter gives the formula. - [name], Nov 30 2026
12b. A129509 (Bala, Sep 10 2024; Arndt, Jul 17 2013) and A167638 (Bala, Sep 10 2024).
 Lemma: g_n(x) = Sum_k C(n,k)^2 x^k satisfies Sum_{n>=0} g_n t^n = Delta^{-1/2}, Delta = 1 - 2(1+x)t + (1-x)^2 t^2
 (g_n(x) = (1-x)^n P_n((1+x)/(1-x)), Legendre g.f.), hence exp(Sum_{n>=1} g_n t^n/n) = 2/(1 - (1+x)t + sqrt(Delta))
 (both sides are 1 at t = 0 and have logarithmic derivative (Delta^{-1/2} - 1)/t; the check reduces to Delta = 1 - 2(1+x)t + (1-x)^2 t^2).
 A129509: t = -x gives Delta = 1 + 2x + 3x^2 - 2x^3 + x^4 =: D and x^3 * 2/(1 + x + x^2 + sqrt(D)) = (1 + x + x^2 - sqrt(D))/2
 since (1+x+x^2)^2 - D = 4x^3. Arndt's CF: the periodic CF G = 1 + q/(1 + q^2/G) gives G^2 - (1+q-q^2)G - q^2 = 0,
 G = (1+q-q^2+sqrt(D))/2, and q^2(1 - 1/G) = (1 + q + q^2 - sqrt(D))/2.
 A167638: x -> 1+x, t = x^2: Delta = 1 - 4x^2 - 2x^3 + x^6, and 1 + 2x^3/(1 - 2x^2 - x^3 + sqrt(Delta)) =
 (1 + 2x - x^3 - sqrt(Delta))/(2x(1+x)) since (1-2x^2-x^3)^2 - Delta = 4x^4(1+x). QED  (E: to x^79.)
12c. A371798 (S. Spezia, Dec 27 2024): a(n) = [x^n] 1/((1+x^2)(1-x)^n). Lagrange: Sum_n t^n [x^n] F(x) phi(x)^n = F(w)/(1 - t phi'(w)),
 w = t phi(w); with phi = 1/(1-x), w = (1-s)/2, s = sqrt(1-4t), one gets (1+s)/(s(3 - s - 2t)), which equals the conjectured
 algebraic function (rationalize; E: to x^79). QED
12d. A038991 (M. Wilson, Apr 05 2025): Dirichlet g.f. zeta(s)zeta(s-1)zeta(s-2)zeta(s-3) means a(n) = Sum_{jklm = n} k l^2 m^3,
 and Sum_{k,l,m} k l^2 m^3 x^{klm}/(1 - x^{klm}) = Sum_{j,k,l,m} k l^2 m^3 x^{jklm}. QED (E: to x^79.)
12e. A163945, A171814: see section 9.
These are reformulations; low value, but each is a valid formal closure of an open "Conjecture" line.

====================================================================================================
## 13. Barred preferential arrangements: A226513 and its rows A226515, A226738, A226739, A226740   [P (via classical OP theory), E; M-]
Conjecture (Bala, Aug 27 2023): row n of A226513 has o.g.f. 1/(1 - (n+1)x/(1 - 2x/(1 - (n+2)x/(1 - 4x/(1 - (n+3)x/(1 - 6x/(1 - ...))))))),
i.e. the S-fraction with alpha_{2k-1} = n+k, alpha_{2k} = 2k (rows 2..5 stated separately in A226515, A226738, A226739, A226740).
Proof. T(n,k) = k! [t^k] (2 - e^t)^{-(n+1)} (entry formula; n bars give n+1 sections, each a preferential arrangement).
 Expanding (2 - e^t)^{-(n+1)} = Sum_{j>=0} binom(n+j, j) 2^{-(n+1+j)} e^{jt} gives T(n,k) = Sum_j w_j j^k with
 w_j = (beta)_j c^j (1-c)^beta / j!, beta = n+1, c = 1/2: the moments of the (normalized) Meixner weight.
 The monic Meixner polynomials satisfy x p_m = p_{m+1} + b_m p_m + l_m p_{m-1} with b_m = (m + (m+beta)c)/(1-c) and
 l_m = m(m+beta-1)c/(1-c)^2 [Koekoek, Lesky, Swarttouw, Hypergeometric Orthogonal Polynomials and their q-Analogues,
 Springer 2010, Sec. 9.10, normalized recurrence (9.10.4)]; for c = 1/2: b_m = 3m + beta, l_m = 2m(m + beta - 1).
 By the classical correspondence between moments and J-fractions (Flajolet 1980, Viennot; Wall's book) the o.g.f. of the
 moments is 1/(1 - b_0 x - l_1 x^2/(1 - b_1 x - l_2 x^2/(1 - ...))). The even contraction of the S-fraction with
 coefficients alpha_i is the J-fraction with b_0 = alpha_1, b_m = alpha_{2m} + alpha_{2m+1}, l_m = alpha_{2m-1} alpha_{2m};
 with alpha_{2m-1} = n+m, alpha_{2m} = 2m this gives b_0 = n+1 = beta, b_m = 2m + n + m + 1 = 3m + beta,
 l_m = 2m(n+m) = 2m(m + beta - 1). QED
 E: rows n = 0..7 to x^39 (code/a226513.py); rows 2..5 equal the data of A226515, A226738, A226739, A226740.
 Status: still conjectural in all five entries; no pending edits. (Row 0 is the classical S-fraction of the Fubini numbers.)
 Ready-to-submit (A226513; same text for A226515, A226738, A226739, A226740 with n = 2..5):
  Peter Bala's conjectured continued fraction is correct. T(n,k) = Sum_{j>=0} binomial(n+j,j)*j^k/2^(n+1+j) is the k-th moment
  of the Meixner weight with beta = n+1, c = 1/2, whose monic orthogonal polynomials have recurrence coefficients
  b_m = 3m + n + 1 and lambda_m = 2m(m+n) (Koekoek-Lesky-Swarttouw, Sec. 9.10). Hence the o.g.f. of row n is the J-fraction
  1/(1 - (n+1)x - 2(n+1)x^2/(1 - (n+4)x - 4(n+2)x^2/(1 - ...))), which is the even contraction of the stated S-fraction
  (alpha(2m-1) = n+m, alpha(2m) = 2m). - [name], Nov 30 2026

====================================================================================================
## 14. One theorem for ~20 S-fraction conjectures of Bala (negative-binomial / Meixner moments)   [P (via classical OP theory), E; M-]
Theorem. Let A > 1 (or formal), beta formal, s a scalar. The o.g.f. of the sequence with e.g.f.
 (I)  (A - (A-1) e^{s t})^{-beta}            is the S-fraction with alpha_{2k-1} = s (A-1)(beta+k-1), alpha_{2k} = s A k;
 (II) e^{beta s t} (A - (A-1) e^{s t})^{-beta} is the S-fraction with alpha_{2k-1} = s A (beta+k-1),   alpha_{2k} = s (A-1) k,
 where "S-fraction" means 1/(1 - alpha_1 x/(1 - alpha_2 x/(1 - alpha_3 x/(1 - ...)))).
Proof. Scaling t -> st multiplies all alpha_i by s, so take s = 1. Put c = (A-1)/A in (0,1). Then
 (A - (A-1)e^t)^{-beta} = (1-c)^beta (1 - c e^t)^{-beta} = Sum_{j>=0} w_j e^{jt},  w_j = (1-c)^beta (beta)_j c^j / j!,
 so the sequence is the moment sequence m_k = Sum_j w_j j^k of the Meixner weight; in case (II) it is the moment sequence of
 the shifted variable j + beta. The monic Meixner polynomials satisfy x p_n = p_{n+1} + b_n p_n + l_n p_{n-1} with
 b_n = (n + (n+beta)c)/(1-c) = nA + (A-1)(n+beta),  l_n = n(n+beta-1)c/(1-c)^2 = n(n+beta-1)A(A-1)
 [Koekoek-Lesky-Swarttouw, Hypergeometric Orthogonal Polynomials and their q-Analogues, Springer 2010, (9.10.4)];
 for the shifted variable b_n -> b_n + beta. By the moment/J-fraction correspondence [P. Flajolet, Combinatorial aspects of
 continued fractions, Discrete Math. 32 (1980), Thm. 1 & Prop. on orthogonal polynomials; H. S. Wall, Analytic Theory of
 Continued Fractions, 1948] Sum m_k x^k = 1/(1 - b_0 x - l_1 x^2/(1 - b_1 x - l_2 x^2/(1 - ...))). An S-fraction with
 coefficients alpha_i has even contraction b_0 = alpha_1, b_n = alpha_{2n} + alpha_{2n+1}, l_n = alpha_{2n-1} alpha_{2n}, and
 (I): alpha_1 = (A-1)beta = b_0; alpha_{2n} + alpha_{2n+1} = An + (A-1)(beta+n) = b_n; alpha_{2n-1}alpha_{2n} = (A-1)(beta+n-1)An = l_n.
 (II): alpha_1 = A beta = b_0 + beta; alpha_{2n} + alpha_{2n+1} = (A-1)n + A(beta+n) = b_n + beta; alpha_{2n-1}alpha_{2n} = l_n. QED
 For beta a polynomial variable (A079641, A195204, A195205) the coefficient of x^n on each side is a polynomial in beta,
 and equality for all real beta > 0 gives equality of polynomials.
Corollaries (Bala's conjectured S-fractions; all checked to x^29 against moments and against the entry data, code/meixner.py,
 code/meixner_poly.py, out/meixner.out; all still marked conjectural, no pending edits on 2026-11-30):
  case (I), s = 1: A004123 (A=3, beta=1: 2,3,4,6,...), A305404 (3, 1/2), A354242 (5, 1/2), A354253 (9, 1/2), A346982 (4, 1/3),
   A346983 (5, 1/4), A346984 (6, 1/5), A346985 (7, 1/6), A365555 (7, 1/3), A365556 (7, 2/3), A365557 (7, 5/6),
   A226513 rows (2, n+1) incl. A226515, A226738, A226739, A226740 (section 13), A079641 (2, beta = x, triangle);
  case (I), s = 2: A352117 (2, 1/2), A365782 (3, 1/4), A365794 (3, 3/4);
  case (II), s = 2: A276371 (2, 1/4), A365777 (2, 3/4), A162314 (2, 1) [the printed general term "3*n*x ... 2*n*x" is a typo:
   the coefficients are 4,2,8,4,12,6,..., i.e. 4n and 2n, as the printed initial terms show];
  case (II), s = 1: A195204 (2, beta = x), A195205 (3, beta = x).
 Bala's general conjecture stated in A346982 and A365555 ("e.g.f. 1/(r+1 - r*exp(s*x))^(m/s) corresponds to the S-fraction
 1/(1 - r*m*x/(1 - s*(r+1)*x/(1 - r*(m+s)*x/(1 - 2*s*(r+1)*x/ ...)))") is case (I) with A = r+1, beta = m/s.
 Value: these are all instances of one classical fact; useful as a clean-up of ~20 entries, not deep.
 Ready-to-submit (general form, to put in A346982 and A365555, and referenced from the others):
  The conjectured S-fractions are correct. 1/(r+1 - r*exp(s*x))^(m/s) is the e.g.f. of the moments of s*J where J has the
  negative binomial (Meixner) distribution P(J=j) = (m/s)_j*c^j*(1-c)^(m/s)/j!, c = r/(r+1). The monic Meixner polynomials
  have recurrence coefficients b_n = (r+1)n + r(n+m/s) and lambda_n = r(r+1)n(n+m/s-1) (Koekoek-Lesky-Swarttouw, (9.10.4)),
  which gives a J-fraction for the o.g.f. (Flajolet 1980); it is the even contraction of the stated S-fraction. Similarly,
  exp(m*x)/(r+1 - r*exp(s*x))^(m/s) (shifted distribution) has the S-fraction with partial numerators s*(r+1)*(m/s+k-1) and s*r*k
  (cf. A276371, A365777, A162314, A195204, A195205). - [name], Nov 30 2026

====================================================================================================
## 15. Tangent numbers: A000182 and A024283 (Bala, Dec 15 2025)            [P, E; M- (CF transformation)]
Conjectures: A000182: Sum_{n>=1} T_{2n-1} x^n = x(1 + 2x R), A024283: o.g.f. = x R, where
 R = 1/Z_1,  Z_j = 1 + x - (2j+1)^2 x/(1 - 4j(j+1) x/Z_{j+1})   (i.e. 1/(1 + x - 9x/(1 - 8x/(1 + x - 25x/(1 - 24x/(1 + x - ...)))))).
(A024283 a(n) = T_{2n+1}/2 for n >= 1 since (1/2)tan^2 = (tan' - 1)/2; so both say S - 1 = 2xR with S = Sum_{n>=0} T_{2n+1} x^n.)
Proof. Classical S-fraction (Stieltjes 1889, Rogers 1907; Flajolet 1980): S = 1/(1 - a_1 x/(1 - a_2 x/(1 - ...))), a_k = k(k+1).
 Its odd contraction is S = 1 + a_1 x/(1 - (a_1+a_2)x - a_2 a_3 x^2/(1 - (a_3+a_4)x - a_4 a_5 x^2/(1 - ...))), i.e. S - 1 = 2x/Y_1 with
 Y_j = 1 - 8j^2 x - C_j x^2/Y_{j+1},  C_j = a_{2j} a_{2j+1} = (2j)(2j+1)^2(2j+2), since a_{2j-1} + a_{2j} = 8j^2.
 Now put b_j = 4j(j+1) (b_0 = 0) and a = (2j+1)^2 = b_j + 1. A direct computation gives, for any s,
  Z_j - s x = (1 + x - s x - a x) - a b_j x^2/(Z_{j+1} - b_j x).
 With s = b_{j-1}: 1 + x - b_{j-1}x - (2j+1)^2 x = 1 - 8j^2 x and a b_j = C_j, so Y'_j := Z_j - b_{j-1} x satisfies
 Y'_j = 1 - 8j^2 x - C_j x^2/Y'_{j+1}, the same recursion as Y_j. Two sequences of series with constant term 1 obeying this
 recursion coincide (the difference at level j has valuation >= 2 + that at level j+1). Hence Y_1 = Y'_1 = Z_1 and S - 1 = 2x/Z_1 = 2xR. QED
E: to x^39 (code/tangent.py). Status: both still conjectural; A000182's last edits (Nov 2026) only add links.
Ready-to-submit (A000182; similarly A024283): Peter Bala's conjectured o.g.f. is correct. Writing
 Z(j) = 1 + x - (2j+1)^2*x/(1 - 4j(j+1)*x/Z(j+1)), one checks Z(j) - 4(j-1)j*x = 1 - 8j^2*x - (2j)(2j+1)^2(2j+2)*x^2/(Z(j+1) - 4j(j+1)*x),
 so x*(1 + 2x/Z(1)) is the odd contraction of Stieltjes's continued fraction Sum_{n>=0} A000182(n+1) x^n = 1/(1 - 1*2x/(1 - 2*3x/(1 - 3*4x/(1 - ...))))
 (multiplied by x). - [name], Nov 30 2026

====================================================================================================
## 16. Further trivial ones                                              [P, E; T]
16a. A320591 (Bala): Prod_{k>=1}(1 + x^k/(1+x)^k) = (1/2) Sum_n x^{n(n-1)/2}(1+x)^n/prod_{k<=n}((1+x)^k - x^k).
 With q = x/(1+x): the n-th term is q^{n(n-1)/2}/(q;q)_n, and (1/2) Sum_n q^{n(n-1)/2}/(q;q)_n = (1/2)(-1;q)_oo = (-q;q)_oo (Euler). QED (E: to x^59)
 Ready-to-submit: Peter Bala's conjectural o.g.f. is correct: with q = x/(1+x) its n-th term is q^(n(n-1)/2)/((1-q)...(1-q^n)), and by
 Euler's identity (1/2)*Sum_{n>=0} q^(n(n-1)/2)/((1-q)...(1-q^n)) = (1/2)*Product_{k>=0}(1+q^k) = Product_{k>=1}(1+q^k). - [name], Nov 30 2026
16b. A090238 (Bala): o.g.f. 1/(1 + t - t F(x)), F = Sum n! x^n: by the column g.f. (Sum_{i>=1} i! x^i)^k (lists of k nonempty
 permutations), Sum_k t^k (F - 1)^k = 1/(1 - t(F-1)). QED (E: 10 rows.)
16c. A204021 (Bala, May 01 2012): rows = coefficients of p_n(x) = det(M_n - x I), M_n = [min(2i-1,2j-1)]_{i,j<=n};
 conj. o.g.f. Sum_{n>=1} p_n t^n = t(1 - x - x^2 t)/(1 - 2t(1-x) + t^2 x^2).
 Proof: M_n = L D L^T (L lower unitriangular all-ones, D = diag(1,2,2,...,2)), so det M_n = 2^{n-1} and M_n^{-1} = L^{-T} D^{-1} L^{-1}
 is tridiagonal with diagonal (3/2, 1, ..., 1, 1/2) and off-diagonal -1/2. Hence p_n = 2^{n-1} det(I - x M_n^{-1}); expanding the
 tridiagonal determinant from the top, e_k := 2^k det(bottom-right k x k block) satisfies e_k = 2(1-x) e_{k-1} - x^2 e_{k-2}, and
 p_n = (1 - 3x/2) e_{n-1} - (x^2/2) e_{n-2} (n >= 2) satisfies the same recurrence; this, with p_1 = 1-x, p_2 = 2 - 4x + x^2,
 p_3 = 4 - 12x + 9x^2 - x^3, gives the rational g.f. (also proves Deleham's recurrence T(n,k) = 2T(n-1,k) - 2T(n-1,k-1) - T(n-2,k-2)). QED (E: 11 rows.)
16d. A333561, A333562: their conjectural o.g.f.s are the columns k = 2, 3 of the o.g.f. formula of A333560, stated there as proved
 by S. Lamphier (Oct 13 2026); not re-proved here — only a cross-reference comment is warranted.

====================================================================================================
## 17. A028362 (self-dual binary codes, a(n+1) = prod_{i=1..n}(1+2^i)) — Bala's S-fraction (Sep 27 2023)   [P (via classical OP facts), E; M-]
Conjecture: Sum_{n>=0} a(n+1) x^n = 1/(1 - 3x/(1 - 2x/(1 - 10x/(1 - 12x/(1 - 36x/(1 - ...))))), alpha_{2k-1} = 2^{k-1}(2^k+1), alpha_{2k} = 2^k(2^k-1).
Proof (for general q; then q = 2). m_n := (-q;q)_n = prod_{i=1..n}(1+q^i) = Sum_k [n,k]_{q^2} q^k  (the Rogers-Szego value H_n(q^{1/2}; q) =
 (-q^{1/2};q^{1/2})_n, here with q -> q^2; e.g. induction with [n+1,k]_Q = [n,k-1]_Q + Q^k [n,k]_Q). The Rogers-Szego polynomials
 H_n(a;Q) = Sum_k [n,k]_Q a^k are the moments of the Al-Salam-Carlitz I polynomials, whose monic recurrence has b_n = (1+a)Q^n,
 lambda_n = -a Q^{n-1}(1-Q^n) [W. A. Al-Salam, L. Carlitz, Math. Nachr. 30 (1965); Koekoek-Lesky-Swarttouw (14.24.3)], so (formally in a, Q)
 Sum_n H_n(a;Q) x^n = 1/(1 - b_0 x - lambda_1 x^2/(1 - b_1 x - ...)) (checked symbolically for n <= 5, code/asc.py).
 With Q = q^2, a = q: b_n = (1+q) q^{2n}, lambda_n = q^{2n-1}(q^{2n} - 1). The S-fraction alpha_{2k-1} = q^{k-1}(q^k+1), alpha_{2k} = q^k(q^k-1)
 has even contraction alpha_1 = 1+q = b_0, alpha_{2k} + alpha_{2k+1} = q^k(q^k - 1) + q^k(q^{k+1} + 1) = (1+q)q^{2k} = b_k,
 alpha_{2k-1}alpha_{2k} = q^{2k-1}(q^{2k} - 1) = lambda_k. QED (the identity holds in Z[q][[x]]; put q = 2.)
E: q = 2 to x^29 and data; symbolic q to x^6 (code/a028362.py). Status: still conjectural, no pending edit.
Ready-to-submit: Peter Bala's conjectured S-fraction is correct, and holds with 2 replaced by any q: Product_{i=1..n}(1+q^i) =
 Sum_k binomial(n,k)_{q^2} q^k is the n-th moment of the Al-Salam-Carlitz I polynomials with base q^2 and parameter a = q, whose
 J-fraction coefficients b_n = (1+q)q^(2n), lambda_n = q^(2n-1)(q^(2n)-1) are the even contraction of the S-fraction with
 coefficients q^(k-1)(q^k+1), q^k(q^k-1). - [name], Nov 30 2026
