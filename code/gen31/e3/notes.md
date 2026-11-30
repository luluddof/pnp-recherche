# G31-E3 scout notes (start 15:07 UTC 30/11/2026)
Network: arxiv.org/abs, arxiv.org/pdf, arxiv.org/search work; export.arxiv.org BLOCKED (403). WebSearch works. pdftotext present.
Parser: bin/parse.py (arxiv search html -> id|title|authors|date).

## C1 integer SOS formulas r*_Z s  [Lit: Lynn arXiv:1810.05163 (2018), Appendix A, compiled from Shapiro's book 2000]
- Table fully exact for r,s<=16 (Yiu). First starred (upper bound only) entries: 10*17<=29*, 10*18<=29*, 10*19<=30*, 10*20<=30*,
  11*17..20 <=32*, then many for r>=11, s>=21.
- Lynn: "[10,17,28]: whether a formula of this type exists remains an open question" (2018). Monotonicity: 10*16=28 => 10*17 in {28,29}.
- Lynn's constraint propagation solved only small types (<= (9,9,16), (4,9,11)) — no SAT solver used. WebSearch: no follow-up 2020-2026 found.
- Files: dl/1810.05163.txt, dl/1709.07729.txt (Shapiro 2017 "Construction of identities for sums of squares").
- r∘s (Hopf-Stiefel, bin/hs.py) for starred entries: 10∘17=26, 11∘17=27, 11∘21=31, 13∘19=31, 18∘18=32, 19∘19=32 -> big gaps vs
  integer upper bounds 29, 32, 42, 43, 50, 56. Suspicious jumps in Lynn/Shapiro table: 11*20<=32 but 11*21<=42*; 13*18=32 but 13*19<=43*.
- Post-2000 constructions checked (grep of [r,s,n] with r,s<=30): Lenzhen-MG-Ovsienko 1007.2337 ([10,12,26],[10,16,28],[10,20,30]),
  Hu-Huang-Zhang 1506.01502 ([10,22,30]), Zhang-Huang 1705.04913, Shapiro 1709.07729: none improves a starred entry with r,s<=30.
  (Not exhaustive: Shapiro's book lower bounds for starred entries NOT obtained; book not accessible.)
- Lynn 1510.05369: "whether existence depends on the base field remains open"; formulas over finite fields "can be found computationally".
  Dugger-Isaksen: real lower bounds (Hopf, K-theory) valid over every field char != 2.
- Newest from Huang group: 2611.11750 (Nov 2026) Becker's conjecture for higher-degree forms (not degree 2).
## C2 matrix-mult / bilinear complexity over F2/F3 [Lit]
- Wang arXiv:2603.07280 (v11 Aug 2026) automated LB framework, code github wcgbg/tensor-rank-lower-bound. Open small gaps (F2):
  <3,3,3> now [21,23] (Wang 2609.06725, Tahir independent); <3,3,4> [25,29]; <3,4,4> [29,38]; full poly mult P6 [16,17], P7 [19,22];
  cyclic C8 [19,22], C10 [22,27]; truncated T6 [13,14], T7 [16,18]; F3: P6 [14,15], cyclic C7 [13,16], negacyclic C9 [19,27].
  <2,3,4> over F2 = 20 (D'Ambrosio); <2,3,3> over F3 = 15 (Wang 2609.06725). Over Q/C <2,3,3> in {14,15} still open. Very active area.
## C3 PT-rank over GF(2) [Lit: Rossman-Zhu arXiv:2512.01227 p.5]
- "So far as we know, over GF(2), it is possible that I_{n^d} has PT-rank n^{d-o(log d)} or even exactly n^d." For d=2,
  PT-rank(I_{n^2}) = project's P(n) (G22a). Hrubes Problem 3 (char 2). Project: P(3)=4 over F2, P_GF2(4)>=5 (SAT, no proof log, G9b).
  Any GF(2) subquadratic construction for d=2 gives n^{0.81d}-type bounds for all d via RZ Prop 6.1 (field-free monotonicity) -> answers RZ remark.
## C4 Naslund Problem 13 / Karam Q1.3 (arXiv:2310.11356): R-rank of Delta_P; Karam: n^{3^{-2^{d+1}}}; linear bound "plausible", no simple
  proof even of >= n. Smallest nontrivial: d=4, e.g. P={12|34}, R={13|24,14|23,3|124,4|123} (slicing argument fails). SAT/exact small n.
## Others checked
- COD decoding delay (Adams-Karst-Pollack, Liu-Li-Kan 1312.7650): settled -> drop.
- Weighing matrices: W(35,25) open (Goldberger et al. 2603.17552 solved sym W(23,16),W(28,25),W(30,17)); heavy competition -> low.
- Hadamard rigidity: no published exact small-rank open table found; Alman 2608.06592 (F3, rank log N/80). Low.
- ECCC and technion hosts: empty reply / blocked today.
## C5 BSR(m,n) = max SOS rank of m x n biquadratic forms = Pythagoras number py of Segre P^{m-1} x P^{n-1}  [very active 2026]
- Qi-Cui-Xu + coauthors: ~12 arXiv papers 2025-11..2026-11 (2601.04965 ... 2611.13858), Zarankiewicz-type LOWER bounds:
  BSR(4,3)>=8 (2602.21570), BSR(5,3)>=10, BSR(5,4)>=12 (Chen 2606.11194), BSR(6,6)>=19, BSR(10,5)>=27, BSR(15,6)>=44, BSR(21,4)>=56.
  Upper bound stated everywhere: BSR <= mn-1 ([11] = Qi-Cui-Xu, Mathematics 14 (2026)). BSR(3,3)=6 (BSSV).
- BSSV arXiv:1902.02754 Thm 1.1: (i) C(py+1,2) < dim R_2 ; (ii) py <= n+1 - min{a(X), codim X} ; Thm 1.3: py >= n+1 - qp(X).
  [P, depends on Lit: Segre P^a x P^b (a,b>=2) satisfies N_3 (Lascoux/Rubei; NOT re-checked)] => BSR(m,n) <= mn-3 for m,n>=3.
  => BSR(4,3) in {8,9}. Not seen in the Qi et al. papers (they keep mn-1); check Marin (Zenodo 10.5281/zenodo.24036320, 2026) — NOT read.
- [E, exact: random integer points, rank mod 2^31-1 full => qp <= k over Q rigorous; minimality only randomized]  bin/qp.py, bin/qp2.py:
  qp(Segre m x n): (3,3)3 (4,3)4 (4,4)6 (5,3)5 (5,4)7 (5,5)8 (6,3)6 (6,4)8 (6,6)12 (7,3)7 (7,7)16 (10,5)16 (15,6)28
  => BSR >= mn - qp: (5,4)>=13 (>12 Chen), (5,5)>=17, (6,6)>=24 (>19), (10,5)>=34 (>27), (15,6)>=62 (>44), (6,3)>=12, (7,3)>=14.
  BUT: C. Marin (Zenodo 2026, cited in Qi-Yu 2611.13858) already used quadratic persistence of Segre: BSR(m,4) >= floor(8m/3)
  (consistent with qp(5,4)=7, qp(21,4)=28). So the qp idea is KNOWN in this community since ~autumn 2026. Our numbers for n != 4
  may or may not be in Marin's note.
- Counting lemma [P, standard]: projecting from a general (smooth) point loses <= current codim quadrics (gradients lie in conormal
  space). => qp >= min k with sum_{i<k}(c-i) >= dim I2. ALL Segre values above match this bound => qp(Segre) values exact (E+P).
## C6 (NEW, strong) Quadratic persistence of Veronese nu_d(P^n), n>=3  [Lit: Blekherman-Wesner lectures arXiv:2105.14315 p.12-13:
  "it is an open question to compute the quadratic persistence of Veronese embeddings of P^n for n > 2"; Conjecture 2.13
  "in each projection step we lose the maximal number of quadrics, given by the codimension"; Problem 2.18: find X with
  py(X) > n+1-qp(X). WebSearch + arXiv phrase search: no 2023-26 paper settling it (only BSSV, Han-Jung-Park 2506.13247).]
- bin/qpver.py [E: upper bound rigorous (integer points, rank mod 2^31-1 => over Q); lower bound by counting lemma (P)]:
  qp(nu_d P^n): (2,2)3 (2,3)6 (2,4)10 [= C(d+1,2), Thm 2.12 check OK]; (3,2)5 (3,3)12 [= survey Ex.2.14 prediction] (3,4)24
  (4,2)8 (4,3)21 (5,2)10 (6,2)14 (7,2)17 — all EQUAL to the counting lower bound => exact values.
- Conj 2.13 step pattern: holds for all above EXCEPT nu_2(P^6): losses 21,20,...,10 then 8 (expected 9), then 2  [N: one seed,
  random points; deviation means general points lose fewer than codim at step 13]. qp still = counting bound (14).
  => Conjecture 2.13 as literally stated appears FALSE at nu_2(P^6) (needs rigorous confirmation: a proof that no choice of
  points loses 9 at step 13; randomized evidence only).
- Consequence: py(nu_d P^n) >= N - qp (BSSV Thm 1.3), N = C(n+d,d): e.g. py(nu_2 P^4) >= 7, py(nu_2 P^6) >= 14, py(nu_3 P^3)>=8,
  py(nu_3 P^4) >= 14, py(nu_4 P^3) >= 11 — compare with known Pythagoras-number bounds for forms (NOT yet compared; e.g. Laplagne
  2306.05959 for quartics in 5 vars).
- nu_2(P^6) step-13 deviation reproduced: seeds 11,12, prime 1e9+7: losses ...,10,8,2 (N, strong).
- Laplagne 2306.05959: p(5,4)>=8 (forms deg 4 in 5 vars = nu_2(P^4)); Scheiderer's bound 7 = our N - qp = 15 - 8. So qp-based py bounds
  likely REPRODUCE Scheiderer's lower bounds (not new py bounds). Value of C6 = settling the qp question / Conj 2.13, not py.
- Problem 2.18 (Blekherman-Wesner): X with py(X) > n+1-qp(X). Segre P^3xP^2: n+1-qp = 12-4 = 8 = known BSR(4,3) lower bound,
  upper bound 9 (BSSV ii, if N_3). If BSR(4,3) = 9 it ANSWERS Problem 2.18. Link C5 <-> C6.
## C1 sanity (bin/csim.py: one-hot colours + aux same-colour vars + conditioned 4-XOR signs, cadical195, WLOG first row/col)
- (5,5,8) SAT 0.0s; (3,9,10) UNSAT 1.2s [table 3*9=11 OK]; (10,10,16) SAT 0.0s; 10x10x15, 10x16x28, 10x17x28: see below.
- (10,10,15) [UNSAT expected, 10*10=16]: not decided in 60 s; (10,16,28) [exists]: NOT found in 120 s. => naive one-hot SAT too weak;
  C1 needs strong symmetry breaking / structured ansatz (Z_2^k-graded, Yiu normal forms) or Lynn-style propagation. Harder than hoped.
- Segre N_p: Rubei (math/0404417, JPAA 2007) N_p iff p<=3 for >=3 factors; two-factor case P^a x P^b (a,b>=2): N_3 believed (Lascoux),
  consistent with BSSV deriving BSR(3,3)=6 from Thm 1.1(ii). Not verified from primary source.
## FINAL RANKING: see report (15:33 UTC). All processes killed.
