# G31-A6b notes — Karam Q1.3 core case P=12|34|56 (d=6)
Start 16:28 UTC 30/11/2026. Budget ~2h30 (until ~18:55).
Types for F5: A=123|456, B=125|346, C=134|256, D=13|2456, E=14|2356 (counts a,b,c,d,e).
## 16:45 Finding 1 (P): Rrk_F5(Delta_{12|34|56}) >= sqrt(n)-ish via restricted flattening.
 Restrict x1,x2 to a p-dim subspace pair (perfect pairing), x3..x6 full; flatten rows (x1,x3,x5) | cols (x2,x4,x6).
 Target rank p n^2. Term ranks: A<=pn, B<=pn, C<=n^2, D<=n, E<=p^2 n. => k >= min(p, n/p) => k >= floor(sqrt n).
## 17:00 Finding 2 (P): every proper subfamily of F5 has Rrk >= n with constant 1 (checked by hand: no A: slice 34 + T1;
 no B: slice 56 + Thm A; no C: slice 12 + T1; no D: T7 X=145; no E: T7 X=135). Hence a decomposition with k<n terms uses
 all 5 types => Rrk_F5 >= min(n,5); Rrk_F5 = 5 at n=5 (all fields).
## Finding 3 (P): kill+flatten. x1,x2 -> dim p; kill E (a(x1,x4)) into x4 (codim p*e), pair x3,x4 dim q=n-pe; X=135:
 target p q n; A<=pn, B<=pq, C<=qn, D<=n. n=6, one term of each type, p=3,q=3: 18+9+18+6=51<54 contradiction => Rrk_F5=6 at n=6.
## 16:50 Theorem 1 (P): Rrk_F5(Delta_{12|34|56}) >= 2 sqrt(n) - 2 (all fields). Proof: t=d+e, p=floor(n/(t+1)); restrict x1,x2 to
 span(e1..ep); kill D into x3, E into x4 (codim p d, p e); pair x3,x4 at dim q=n-pt>=p; x5,x6 full; flatten 135|246:
 a pn + b pq + c qn >= pqn => a+b+c >= min(p,q) = p. So k >= t + floor(n/(t+1)) >= 2sqrt(n)-2.
## Exact (P, via exactlb.py = finite check of kill+flatten inequalities + Finding 2): Rrk_F5 = n for n <= 7 (all fields).
 Method's LB: n=8:7, 9:8, 10:8, 12:9, 16:11 (survivor count vectors e.g. n=8 (a,b,c,d,e)=(1,2,2,1,1)).
## R_max(12|34|56) (28 types): killflat2.py (exponent LP, grid 4): exponent 1/4 (dims n^{1/4},n^{1/2},n^{3/4}, X=135, kill 136|245).
## 16:55 LP results: killflat3 (pair-block orders, grid 12): R_max exponent 1/4 (dims p,p^2,p^3, X=135, kill 136|245 into x5);
 F5 exponent 1/2. Theorem 3 (P): Rrk_R >= floor(n^{1/4})-1 for ALL admissible R in 2|2|2 case (check_rmax.py verifies table).
 => polynomial bound c n^{1/4} for every admissible (P,R) with d<=6 (+ P=1|23|45|67 at d=7 by slicing singleton).
## 17:00 Reduction (P): linear bound for F5 <= Claim H0 (H): b linear maps F_i: F^n->Mat_n, b+rho<=eps n => exists z!=0 with
 min_c rank(I - sum c_i F_i(z)) > rho. Via slicing 56 + Lemma W (see proofs.md sec 4). Only ONE z needed (weaker than A6's Claim H).
 ALS numerics (als.py) unreliable (local minima); not used as evidence.
Files: proofs.md (full write-up), exactlb.py, killflat2.py/killflat3.py, check_rmax.py, table.py, flatlp.py, als.py.
## 17:15 H0 partial (P): holds if (b^2+b+1) rho < n (majority-eigenvalue linearization on a (b+1)-dim z-subspace). Gives only
 n^{1/3}-type bound via Lemma W -> no improvement over Theorem 1. Linear bound remains open (needs H0 with b ~ eps n).
## 17:25 IMPROVEMENT (P): killflat2/3's partner rule was over-conservative. Part-order model (kfgen.py: both coords of a pair
 start at F^n, kills with sources in earlier pairs, pairing lemma) gives exponent 1/2 for R_max(12|34|56):
 all dims p=floor(sqrt n), X=135, order 12,34,56; kill the six types 14|2356 (14->x4), 1456|23 (23->x3), 16|2345 (16->x6),
 1346|25 (25->x5), 1236|45 (45->x5), 1245|36 (36->x6), each at cost p; all other 22 types have flattening <= p^2 (t111.txt).
 => Theorem 3' : Rrk_R(Delta_{12|34|56}) >= floor(sqrt n) - 1 for EVERY admissible R. (F5 has exponent 1/2 too: optimal for method.)
## 17:02 certificates (cert.py) for n=7 checked by hand for (1,1,1,1,2) [57<60] and (1,1,2,1,1) [3<4]. exactlb trusted.
 H0-partial cannot refute n=8 survivors (needs 3(a+b)<n with min(a,b)=1).
## 17:08 Theorem 4 (P): d=7, P=12|34|567, all admissible R: Rrk >= ~n^{1/3}/2 (kfgen grid 6 exponent 1/3; check_d7.py; proof in
 proofs.md 3b: x3,x4 restricted to p=n^{1/3} dims, kill 34-together types at cost <= p^2, slice 12 and 567 at points).
 => (with A6's d=7 machine claim) every admissible (P,R) with d<=7 has Rrk >= c n^{1/3}.
## 17:15 NEW (P): Lemma S (single-map H0): G: F^n -> Mat_n linear, 2 rho < n => exists y != 0 with min_t rank(I - tG(y)) > rho.
 Proof: else generic G has unique eigenvalue mu of geom. mult >= n-rho > n/2; Galois-invariant + integral over F[y] => mu in F[y]
 (char p: mu^{p^s}), homogeneous deg 1 => linear form l; rank(G(y)-l(y)I)<=rho holds identically; y0 in ker l: rank G(y0)<=rho
 contradicts y0 bad (rank G(y0) >= n-rho). => Lemma W applies when min(a,b)=1 and 2(a+b)<n (then c+d+e>=n);
 symmetric slicing (fix x1,x2,x5,x6; forms on 125 (B) and 256 (C)): min(b,c)=1 and 2(b+c)<n => a+d+e>=n.
 Plan: add these rules (W1,W2) + Section-5 partial H0 rules to exactlb -> push exact frontier beyond n=7.
## 17:12 exactlb2.py (KF + W1 + W2 with Lemma S / Sec.5 H0): Rrk_F5 = 8 at n=8 (P). Frontier LB: n=9,10: 8; n=11: 9 (surv
 (2,2,3,1,1),(2,3,2,1,1),(3,2,2,1,1)); n=12: 9; n=13: 10. (lbtable2.log)
 Sketch (H, not written): 2-map version of Lemma S with ~5 rho < n via Galois + case analysis; does not reach n=9 (needs 2rho<n).
 Generalising Lemma S to b maps: error accumulation l*rho on spans => only (b^2..)rho<n; obstacle = S(z) without K-rational points.
## R_max(12|34|56) SAT n=4 k=3 (R1's mysat, 290 s): no answer (timeout).
## 17:18 d=8, P=12|34|56|78 (|R_max|=120): Lemma KF exponent = 0 (kfgen2 grid 4, all X, all part orders) -> KF gives NO
 polynomial bound for 4 pairs. Running greedy minimal failing subfamily (minfail8.py, grid 2 transversal proxy).
## SUMMARY (status at ~17:15; timestamps above after 17:00 are approximate)
P  Thm 1: Rrk_F5 >= 2sqrt(n)-2.   P  Thm 3: Rrk_R(Delta_{12|34|56}) >= floor(sqrt n)-1 for every admissible R
   => every admissible (P,R), d<=6: Rrk >= c sqrt(n) (with A6 P+ results); also P=1|23|45|67.
P  Thm 4: d=7, P=12|34|567: >= ~n^{1/3}/2.   P Prop 2 + exactlb2: Rrk_F5 = n for n <= 8 (all fields); frontier n=9 (LB 8).
P  Lemma S (one-map H0 with 2rho<n), Sec.5 partial H0, Lemma W reduction: linear bound for F5 <= H0 (H) for b ~ eps n maps.
N/E LP: Lemma-KF strategies are limited to exponent 1/2 for 2|2|2 (F5 and R_max), 1/3 for 12|34|567, and give 0 for 12|34|56|78.
## 17:20 minfail8 (grid-2 transversal proxy) gave a 14-type family, but kfgen2 grid 4 all-X proves exponent 1/4 on it (t8.py):
 proxy too weak; the true KF-minimal core for 12|34|56|78 is not determined. Running kfgen2 grid 6 on full R_max (kf_d8_g6.log).
## 17:36 d=8 P=12|34|56|78: kfgen2 grid 6 -> exponent 1/6 (dims 1,p,p,p^2 with p=n^{1/6}, X={4,6,8}, order 34,78,56,12, 20 kills);
 check_d8.py verifies. Theorem 5 (P): Rrk >= c n^{1/6} for all admissible R. (grid 4 had given 0.) Other d=8 P not examined.
## FINAL: see proofs.md sections 1-8. No processes of mine running.
