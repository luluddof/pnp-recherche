# G31-R2 review notes (object: code/gen31/a5/proofs.md)
start 2026-11-30 16:33 UTC
## status
- [ ] 1 A207569/A215066 Key Lemma
- [ ] 2 A143062/A203568
- [ ] 3 A006958/A225114
- [ ] 4 A194530
- [ ] 5 Meixner
- [ ] 6 trivial spot checks
- 1 DONE: Key Lemma proof checked line by line (T_k derivation, E(z) functional eq, exponent algebra, q-Newton). Caveat: "any topology"
  too general -> needs linear (ideal) topology / boundedness of C_N; fine in Q[[x]]. Indep. check r1_*.py: (a),(b),(c) to x^120,
  generic Key Lemma 2 random instances to x^120, T_k k<=12 symbolic, D_N divisible N<=7, A215066 to t^45 + data. No pending drafts.
- 2 DONE: RF limits, Lemmas 1-4, SYM, telescoping, N-family all rechecked by hand; r2_fine.py to x^400 incl. N=1..9 with explicit P.
  cosmetic typo proofs.md l.81: F = 1 - q + q^2 - q^5 + q^7 ..., not "1 - q + q^3 - q^6 + q^7".
- 3 DONE: (A),(B), h-recurrence, CF->T(0,1)/T(0,0), Temperley eq, cutting argument checked by hand. r3_polyo.py: H vs b006958 to n=80,
  Hanna CF==1+H, Kurkov 1/(2-K) vs DP to q^80 and A225114 data n<=30, brute-force skew shapes n<=9. A006958 CF is not labelled
  conjecture (formula w/o proof); entry already has Bala's N/D = T(0,1)/T(0,0).
- 4 DONE: substitution s=1/(1+z), q=1/(1+y) ok; uniqueness via total degree contraction (proofs.md says "degree by degree", ok).
  AJ arXiv 1309.6669 checked: Thm 2.1 F1=F3 exactly as used (P=1-y,Q=1-x); Prop 2.3 == Key Lemma of item 1 in Q[[x,y]].
  NB: (a) of A207569 actually follows from AJ Prop 2.3 by substitution y=1-p, x=1-p^2 (no new point needed); (b) needs Q=-q (new).
  r4_khamis.py: W from Khamis eq (fmpz_mpoly, deg<=26) -> data 25 terms, (1),(2), [z^m] formula m=1..5.
- 5 DONE: theorem rechecked (Meixner recurrence, A^{-beta}=(1-c)^beta, contraction, shift, scaling). r5_meixner.py: egf moments ==
  theorem S-frac == Bala printed S-frac == data, to x^60, for A346982, A365555, A162314 (with 4n,2n), A004123, A276371, A352117,
  A226513 rows 0..5. Printed 3n,2n in A162314 gives 1,3,15,... -> typo claim confirmed. r5_sym.py: Bala general conj (symbolic r,s,m)
  and case (II) (symbolic A,b,s) to x^6.
- 5b: all 11 further scalar entries of sec.14 (A305404, A354242, A354253, A346983-5, A365556-7, A365782, A365794, A365777): printed
  CFs read & match theorem params; egf==theorem S-frac to x^60 + data (r5_more.py). A079641, A195204, A195205: egf moments vs
  triangle data 7 rows (r5_poly.py); polynomial CF covered by r5_sym.py generic check. All drafts: "No pending changes".
- 6 DONE: A053253, A113411 (3 gfs), A292042 proofs read; r6_trivial.py to x^300 vs definitions.
- Literature: AJ 2014 p.6 remark explicitly asserts (sketch: "appropriate adaptation") equality at p0 q0^{2k}=1 inf. many k -> covers
  A207569(b) point (1,-1) in sketch only; A5 acknowledges. Hwang-Jin v2 (Oct 2020) predates Bala's conj. arXiv search: no proof found
  (only congruence papers on A158690 etc.).
- Status: all reviewed conjectures still in entry text; /draft pages "No pending changes" (2026-11-30).
## VERDICTS: 1 CONFIRMED w/ minor correction (topology); 2 CONFIRMED (cosmetic typo l.81); 3 CONFIRMED; 4 CONFIRMED; 5 CONFIRMED; 6 CONFIRMED.
