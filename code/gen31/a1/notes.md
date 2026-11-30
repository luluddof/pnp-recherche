# G31-A1 notes (start 15:34 UTC 30/11/2026)
Scripts: bin/vk.py (reformulated kernel computation, mod p=33554393), copies of scout scripts bin/qpver.py qp2.py qp.py.
Papers: dl/2105.14315.txt (BW lectures), 1902.02754 (BSSV), 1305.0642 (Blekherman-Iliman-Kubitzke = ref [10] of BW), 2611.13858.

## Task 1: definitions [Lit 2105.14315 p.12-13]
- Def 2.9: qp(X) = least k s.t. EXIST points v1..vk in X with X_{v1..vk} having no quadrics. Lemma 2.11 [BSSV]: general points compute qp.
- Conj 2.13 (cf. [9],[10]=BIK): "In each projection step we lose the maximal number of quadrics, which is given by the codimension."
  Ex 2.14: nu_3(P^3): 16+15+...+5 = 126 => conj says qp=12. "Open question to compute qp of Veronese of P^n for n>2" (p.13).
- Problem 2.18: find X with Pythagoras number > n+1-qp(X).
## Key reformulation [P, easy]
- I_2(X_{v1..vk}) = {Q in I_2(X): Q v_t = 0 all t}. For X = nu_d(P^n), v_t = nu_d(u_t), Z={u_t}:
  Q in S^2(S^d V*) with Q(u_t^d, .)=0  <=> Q in S^2(W), W=(I_Z)_d.  Q in I_2 <=> image in S_{2d} is 0.
  => kernel_k = dim ker( S^2 (I_Z)_d -> S_{2d} ) = C(w+1,2) - dim (I_Z)_d^2 , w = N-k (general points).
  => Conj 2.13 <=> multiplication S^2 (I_Z)_d -> (I_Z^(2))_{2d} has maximal rank (as long as k<=qp) for general Z,
     using AH (dim I^(2)_{2d} = C(n+2d,n) - k(n+1)). Identity checked: C(N-k+1,2)-C(n+2d,n)+k(n+1) = D - sum_{i<k}(c-i).
  This is exactly BIK's question 1.1 (dim I_{2d}^2 vs I_{2d}^(2)) = faces of Sigma vs P cones.
## Computations (vk.py, seed 1,2) [E for upper bounds: rank mod p <= rank over Q at the same integer point; generic kernel <= that]
- all match counting bound (no deviation) for (n,d)=(2,2..5),(3,2),(3,3),(3,4),(4,2),(4,3),(5,2),(7,2),(8,2),(9,2),(10,2)
- (6,2): deviation at k=13: kernel 2 vs expected 1. qp=14 still.
## Task 4: BSR (done 15:55)
- N_3 for P^a x P^b (a,b>=2): [Lit] Lascoux / Pragacz-Weyman, quoted as Thm 6 in Rubei math/0404417 ("N_p iff p<=3"). So BSSV 1.1(ii)
  gives BSR(m,n) <= mn-3 for m,n>=3 [P, correct] BUT superseded:
- [Lit] C. Marin, Zenodo 10.5281/zenodo.24036320 (8 Nov 2026), text fetched via raw.githubusercontent.com/karlesmarin/karlesmarin.github.io
  (dl/marin/qp_bsr.txt): qp(P^{m-1}xP^2)=m, qp(P^{m-1}xP^3)=ceil(4m/3) (proofs), qp<=n*ceil(m/3); Prop 7 table widths 5,6:
  (m,5) m=5..18 qp = 8,10,12,13,15,16,18,19,21,22,24,25,27,29 ; (m,6) m=6..14: 12,14,15,17,19,21,23,25,26 (mod-p certified, = s0 counting bound)
  => BSR(5,5)>=17, (6,6)>=24, (10,5)>=34 ALREADY THERE. BSR(m,4)>=floor(8m/3) => (5,4)>=13 already there.
  Thm 9: BSR <= mn - max(m,n) + 1 (beats mn-3 except (3,3)); BSSV Thm 2.1(i) better for n>=5.
  Notes "qp(P^6xP^3)=10 > s0=9": counting bound / Conj-2.13 analogue FAILS for Segre in width 4.
- Later Marin notes (README list): BSR(m,3)=2m (zenodo 24051362) => BSR(4,3)=8; BSR(4,4)=11 (24055900); BSR(m,4)<=3m-1, 5<=m<=16 (24522234).
- Only scout item not literally in Marin: BSR(15,6)>=62 (qp(15,6)=28) — trivial extension of Marin's Prop 7 table. NOT novel in substance.
- zenodo.org / doi.org blocked from this session; github raw works.
- More: (11,2) qp=36, (12,2) qp=41, (5,3) qp=34: all = counting bound, no stepwise deviation (seed 3).
## Closed formula (counting bound) [P, algebra]
- d=2: with N=C(n+2,2), G=n(n+1)(n+2)(n-5)/12: qp_count = N - w+, w+ = largest integer w with w^2-(2n+1)w-G <= 0.
  values n=2..15: 3,5,8,10,14,17,21,25,30,36,41,47,54,61 ; asymptotically (1/2-1/(2 sqrt 3)) n^2 ~ 0.2113 n^2.
  general d: same with G_d = 2C(n+2d,n) - 2(n+1)C(n+d,n).
- Lower bound qp >= qp_count is [Lit] BSSV Cor 3.7 (d <= s c - C(s,2)), also BW Thm 2.3(iv)+projection.
## Task 4 extra: Marin notes qp(P^6xP^3)=10 > s0=9 (Segre counterexample to counting-bound tightness).
## Gale/syzygy reformulation of the (6,2,13) defect [P, sketch]: kernel_13 = dim{syzygies of degree 4 with coefficients in I_2} - 105;
  equivalently evaluation of degree-4 syzygies at the 13 points into (+)_t K_t (dim 13*9=117) has rank 116 instead of 117.
- Pencil structure (pencil.py, seeds 5,6): the 2 extra quadrics on P^14 (containing phi(P^6), phi = |2H - 13 pts|) have rank 15,
  pencil det has 15 distinct roots, singular members rank 14; no common vertex (common.py: extra common kernel 0 at k=11,12,13).
## KEY (16:15): Conj 2.13 for Veronese == Iarrobino-Kanev conjecture on h_{2d}(I_Z^2) [Lit: Scheiderer arXiv:1603.05430, Conj 3.8 =
   IK book LNM 1721 Conj 3.25 (misprints; cf Conj 3.20)]: n vars, N_{d-1}<=s<N_d general points:
   h_{2d}(I^2) = max{ns, N_{2d} - C(N_d-s+1,2)} (except AH cases (3,2,5),(4,2,9),(5,2,14) with min).  Proved n=3, and N_d-n<=s<N_d.
   Equivalent to our maximal-rank statement dim I_d^2 = min(C(w+1,2), dim I^(2)_{2d}).
 - (7 vars, d=2, s=13) = nu_2(P^6), k=13: IK predicts h_4 = max(91, 210-120) = 91; we find dim(I^2)_4 = 118, h_4 = 92.
   => apparent COUNTEREXAMPLE to IK Conj 3.25 (as transcribed by Scheiderer).  Need: original wording; novelty search.
 - mr.py scan (seed 1): max rank of S^2(I_Z)_d -> I^(2)_{2d} holds for ALL k in (n,d) = (2..8,2),(2,3),(3,3),(4,3),(2,4)
   EXCEPT (6,2,k=13) [defect 1].  (mod p: a defect found mod p is only an upper bound on rank_Q; but exact Q runs below confirm.)
 - Exact Q (exactq.py, coords uniform in [1,1e6], seeds 1,2,3): kernel_13 over Q is exactly 2 (Z-nullspace verified A*K=0, rank mod p 194).
   Monte Carlo: if generic kernel were 1, some 195-minor (deg<=390 in u) is nonzero; Schwartz-Zippel => P(all 3 trials) <= (390/1e6)^3 ~ 6e-11.
 - Scheiderer Cor 3.9: p(n,2d) >= N_d - s_min IF IK holds at s=s_min. s_min = our counting bound; our qp computations (full rank mod p at
   integer points at k=s_min) PROVE IK at s_min for the computed (n,d) => Scheiderer's bounds unconditional there (probably known: "verified
   for small n,d").
## 16:05 scan 2 (mr.py seed 2): max rank for ALL k in (9,2),(10,2),(3,4),(2,5),(5,3). => only defect found anywhere: (6,2,13).
 - Rigour of "max rank holds" outputs: r_p(point) <= r_Q(point) <= r_generic <= min(C(w+1,2), AH value), and r_p = min(C, sym_p) with
   sym_p >= AH  => equality: IK Conj 3.25 PROVED (E + AH theorem [Lit]) for all s in range for (n_vars,d) = (3..11,2),(3..6,3),(3,4),(4,4)*,(3,5)
   (*(4,4) only for k<=qp via vk.py). Exception (7,2,13).
 - "All choices" argument [P]: any special choice has kernel_13 >= generic kernel (semicontinuity) and cumulative losses <= 186 after
   12 steps; losing 9 at step 13 would need kernel_13 = 1 < 2. So if generic kernel_13 = 2, Conj 2.13's step pattern fails for EVERY choice.
 - Exact Q at k=12 (kernel 10), 13 (kernel 2), 14 (kernel 0) at random integer configs in [1,1e9]^91 (exactq.py, ~0.2 s each).
 - Structural tests (no explanation found): defect hyperplane H_x NOT intrinsic to projected 12 pts in P^5 (intrinsic.py);
   base locus of H_x = just the 12 points (baseloc5.py, Groebner mod 32003); Hadamard-square test negative (hadam.py).
 - Reformulation [P]: kernel_13 = 1 + h^1(I_Y(2)), Y = image of Bl_13 P^6 by |2H-E| in P^14: i.e. Y is NOT 2-normal (S^2 H^0(L) -> H^0(L^2)
   not onto, L=2H-E), uses AH (h^0(4H-2E)=119).  Catalecticant view: tangent space to {rank Cat_{2,2} <= 13} at general point of
   sigma_13(nu_4 P^6) has dim 92 > 91 = dim sigma_13 > 90 = expected dim.
## 16:20 qp upper bounds at s_min (atk.py, kernel 0 mod p at integer pts => qp<=s_min rigorous; with counting => qp = s_min) [E+Lit]
 (n,2): n=13:47, 14:54, 15:61, 16:68, 17:76, 18:84 ; (6,3)=51 (7,3)=73 (8,3)=101 ; (4,4)=48 (5,4)=88 ; (4,5)=94 ; (3,6)=65 (3,7)=97 ;
 (2,6)=21 (2,7)=28 (= C(d+1,2), Thm 2.12 check).  [vk.py mons() bug fixed: product(range(d+1)) blew up for n>=12]
 Full table d=2: n=2..18: 3,5,8,10,14,17,21,25,30,36,41,47,54,61,68,76,84 = closed formula.
## 16:35 Monte Carlo batch (mc.sh -> mc.txt): 10 more exact-Q trials, coords uniform in [1,1e9]: kernel_13 = 2 in all.
   Error bound if generic kernel were 1: (390/1e9)^10 < 1e-64.  STATUS of (6,2,13): generic kernel in {1,2} RIGOROUS (E+P);
   = 2 Monte-Carlo-certain (E-rand); NO structural proof found.
 - mr3 scan (seed 3, before timeout): max rank all k for (11,2),(12,2),(6,3),(4,4),(3,5),(2,6),(3,6).
 - Expected kernel = 1 also at (2,2,k=2),(4,2,k=7),(11,2,k=35): no defect there => (6,2,13) looks sporadic.
 - Ideas tried for a proof (failed/incomplete): catalecticant component of dim 92 (cactus families too small); Koszul duality
   K_{0,2}(X,L)^* = K_{8,5}(X,K_X;L) (Green duality hypotheses hold: H^i(X, jL)=0 for 1<=i<=5, j=-4..1); Lefschetz reduction
   to curve C = 5 quadrics through 13 pts (g=49), L_C = K_C - (H+sum p), deg 51 in P^9: claim <=> C not quadratically normal.
   Parity/skew-form explanation not found.
 - Literature to check (not accessible here): IK book LNM 1721 Sect. 3.2 (Conj 3.20/3.25 + tables?); Geramita-Gimigliano-Pitteloud,
   Math. Ann. 301 (1995) "Graded Betti numbers of some embedded rational n-folds" (Bl_s P^n by |dH-E|, quadratic normality).
## Consequences IF generic kernel_13 = 2 (all [P] given that):
 (a) BW Conj 2.13 (stepwise) false for nu_2(P^6) at step 13, for EVERY choice of points; qp(nu_2 P^6)=14 unaffected.
 (b) IK Conj 3.25 (Scheiderer Conj 3.8) false at (n=7 vars, d=2, s=13): h_4(I^2)=92 not 91.
 (c) BIK (1305.0642) naive bound (first gap at k=14 for (n,2d)=(7,4)) not sharp: dim P_{7,4}(Gamma)=119 > dim Sigma_{7,4}(Gamma)=118 for
     13 general real points (uses BIK Prop 1.3/1.5: d-independence generic for k<=21) => PSD non-SOS septenary quartics with 13 general zeros.
## 16:55 STRUCTURE FOUND (kron.py, fspace.py, seeds 1,2): pencil diagonal convention bug in pencil.py (diag v instead of 2v) -> its
   "rank 15" output is WRONG. Correct: every member of the extra pencil has rank 10; Kronecker type = 5 blocks with eps=1:
   Q_t = sum_{j=1}^5 f_j (g_j + t h_j), f_j spanning a 5-dim F subset I_Z(2) with exactly 5 linear syzygies, dim (F)_3 = 30
   => F = I(V_5)_2 of a quintic del Pezzo 3-fold V_5 (Pfaffians of 5x5 skew linear M) containing Z.
   Mechanism: g = M^T m with m: V->k^5 linear, m(u_t) in ker M(u_t) (rank 2 at points of V_5): sum f_j g_j = m^T M Pf(M) = 0.
   PLAN (rigorous proof): incidence I={(M,m1,m2,Z)}: per point 7 smooth conditions (M(u)m_a(u)=0, a=1,2, m1(u)^m2(u)!=0);
   dim I >= 231-91 = 140; if fiber tangent (Jacobian in (M,m)) has rank 91 at a mod-p point P, Hensel-lift to Z_p, fiber dim <= 49
   => projection to Z-space dominant => generic kernel >= 2.
## 16:45 RIGOROUS PROOF of generic kernel_13 >= 2 for nu_2(P^6)  [P (unreviewed) + E (exact mod-p certificate)]  bin/proof.py
 Construction: M = 5x5 skew matrix of linear forms on V=C^7, f = Pf(M) (I(V_5)_2), m1,m2: V -> C^5 linear with
   M(u_t) m_a(u_t) = 0 (t=1..13). Then g^a := M^T m_a vanish on Z, f vanish on Z (rank M(u_t) <= 2), and
   kappa_a := sum_j f_j (.) g^a_j in S^2(I_Z(2)) maps to m_a^T M Pf(M) = 0 in S_4  => kappa_a in kernel.
 Incidence I = {(c,m1,m2,u) in A^{70+70+91}: M_c(u_t)m_a(u_t)=0, m1(u_t)^m2(u_t) != 0}: each per-point condition is the
   preimage of the smooth codim-7 set {(N,a,b): Na=Nb=0, a^b!=0} under a submersion => every component has dim >= 231-91 = 140.
 Certificate at a mod-p point P extracted from the numerical kernel (seed 1 p=2^31-1; seed 7 p=1e9+7; seed 11 p=2147483629):
   - equations hold; m1^m2 != 0 at all u_t; kappa_1,kappa_2 independent;
   - Jacobian wrt (c,m) (130x140) rank 91, each point block rank 7 (verified by exact bilinear expansion);
   - 7 selected eqs/point + identities a^T N a = b^T N b = a^T N b + b^T N a = 0 force the other 3 (3x3 coefficient minor != 0).
 => Hensel lifts P to a Z_p-point P~ in I (u fixed at integer lift); fiber tangent dim at P~ <= 140-91 = 49 => generic fiber
   dim <= 49 on the component C through P~ (dim >= 140) => pi(C) dense in A^91; kappa_1^kappa_2 != 0 on dense open of C
   => for generic Z (over Qbar_p, hence over Q(u), hence C) kernel_13 >= 2.  With exact-Q kernel = 2 at integer points:
   GENERIC kernel_13 = 2 EXACTLY.
 COROLLARIES (rigorous now): (a) BW Conj 2.13 false for nu_2(P^6) (step 13 loses 8 < 9 = codim) for every choice of points;
   (b) IK Conj 3.25 (Scheiderer Conj 3.8) false at (7 vars, d=2, s=13): h_4(I_Z^2) = 92 != 91;
   (c) BIK: dim P_{7,4}(Gamma) = 119 > 118 = dim Sigma_{7,4}(Gamma) for 13 general real points (naive bound 14 not sharp).
 Heuristic explanation of why (6,13) is special: dim{V_5 in P^6} + dim G(2,25) = 45+46 = 91 = 7*13 conditions.
