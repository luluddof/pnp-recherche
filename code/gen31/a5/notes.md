# G31-A5 notes (OEIS conjectured g.f. proofs)
Start 15:37 UTC 2026-11-30
## Status check (15:45 UTC). entry.json / history?seq=A... / draft/A... saved in dl/A*/ (history URL that works: https://oeis.org/history?seq=AXXXXXX)
- All 8 still state "Conjectural" in current entry text. Last edits all < Nov 2026 EXCEPT A118301: pending (status proposed) edit by Andrew Yezhou Wang, 25-26 Nov 2026: "Peter Bala's conjectural g.f. is correct" + odd-part interpretation (largest part = 1 mod 4) + g.f. Sum x^(4n+1)/Prod_{k=1..2n+1}(1-x^(2n-1)) [typo: should be 2k-1]. No proof text given there.
## Proof ideas (first pass, all to be verified numerically)
- A048285: Bala term = Prod_{j=1..n} x/(1-(x+..+x^j)) ; first-passage decomposition by record levels -> trivial-ish bijection.
- A118301: odd partial sums telescope to Sum x^(4m+1)/(x;x^2)_(2m+1); then = (Q(n)+(-1)^n f(n))/2 with f=A143062; reduces to A143062 conj #1. Proof via Rogers-Fine + telescoping Sum_m q^(m(m-1)/2)/(-q;q)_m = 2 + Rogers-Fine (a->inf,b=-1,t=1/q).
- A053253: telescoping x^n/(x;x^2)_n - x^(n+1)/(x;x^2)_(n+1). trivial.
- A113411: Lambert-series expansions -> definition. trivial.
- A033686: Lambert series with 1/(1-y)^2 -> sigma(3n+2)/3. trivial.
- A292042: (-1)^(n(n-1)/2) = Re((1-i) i^n) + Euler -> trivial.
- A158691: conj = even-index terms of Bala's proven formula; difference = Sum p^(m+1)(p;p)_m = 1 (p=1/(1-x)), telescoping. trivial.
## 16:00 verification (code/verify.py 400 dl): ALL 8 conjectures hold to x^399 (A158691 to x^119; A048285 also vs brute-force DP of Dyck paths to n=60). E.
- A143062 conj #1 literal text has n>=0, giving a spurious x^(-1) term: must read Sum_{n>=1}. Checked with n>=1.
- Lemmas checked: Sum_m q^(m(m-1)/2)/(-q;q)_m = 2 ; Sum_m (-1)^m q^(m(m-1)/2)/(-q;q)_m = 2-2F.
## 16:40 batch 2 (code/verify2.py 200 dl -> out/verify2.out): A138155 (biv. to x^39), A097042, A376628 (both conj + nu(-q)=Sum q^n(-q;q^2)_n), A118302, A203568, A138265, A179525 (a,b), A289313, A207569 (a,b) all True. A207569 (c) False due to float division bug -> fixed (Fraction), rerun.
- A343093: PROVED by M. V. Prizmic (pending edit Nov 28 2026, github link). skip.
- A066999, A213421: conj already resolved in entry (Bala). skip.
- A143062 structure: T := Sum_j (-q)^j/(-q^2;q^2)_j (Somos formula) = Sum_{m odd} d_m = F via RF0 + Lemmas; B = T-1 by symmetric identity Sum t^n/(x;p)_{n+1} = Sum x^n/(t;p)_{n+1}; conj2: S = 2-(1+q)T by v_j telescoping.
- Hard ones left: A207569(a)/(b) == A215066 conj: Sum (-1)^n (q;q^2)_n = Sum (-1)^n (1/q;-1/q)_n in Q[[q-1]]; A179525(a) follows from Andrews-Jelinek 3rd formula (q->1/q).
## 16:2x A207569/A215066 SOLVED (P): key lemma (Andrews-Jelinek arXiv:1309.6669 Thm 2.1 / Prop 2.3, G1=G2):
  Sum_n r^n (1/P;1/Q)_n = Sum_n P Q^n (P;Q)_n (rQ;Q)_n, proven self-contained: D_N := diff of partial sums vanishes at P=Q^-k (k<=N)
  by terminating identity (T_k) [proved via z-generating function + q-Newton expansion x^N = Sum [N,k]_q prod_{j<k}(x-q^j)],
  so D_N = (P;Q)_{N+1} * Laurent poly -> 0 in any completion where (P;Q)_n -> 0.
  (P,Q,r)=(1/q,1/q^2,-1): Sum(-1)^n (q;q^2)_n = Sum p^{2n+1}(p;p^2)_n(-p^2;p^2)_n = [pairing] Sum (-1)^n (p;-p)_n  => A207569 (a), A215066.
  (P,Q,r)=(q,-q,-1): Sum(-1)^n (p;-p)_n = Sum (-1)^n q^{n+1} (q;-q)_n^2 => A207569 (b). (c) <=> (a) by telescoping.
  AJ paper downloaded: dl/hj/aj.pdf (untrusted). Their z-trick is only sketched for points other than (1,1) -> our divisibility argument is cleaner.
## 16:2x proofs.md written (sections 1-9). verify3 (A097042 def, A053254, A163945, A171814, A215066) running -> out/verify3.out
## 16:2x wider search (dl/search2, 140 entries from "conjectural g.f." / "conjectured g.f." first 110 each)
- verify4 (out/verify4.out) all True: A022493 (Bala 2 conj), A194530 ((1),(2) vs data), A390208/A389343 (+brute force), A129509 (Bala exp + Arndt CF), A167638, A371798, A038991.
- A194530 PROOF: Khamis' W(y,z) = Sum_k (s;q)_{k+1}, s=1/(1+z), q=1/(1+y) (iterate functional eq). Andrews-Jelinek F1=F3 (Sum (P;Q)_n = Sum (Q/P)^{n+1}(Q;Q)_n) with P=s,Q=q
  => W = Sum_n (q(1+z))^{n+1}(q;q)_n - 1 => [z^m]W = Sum_n C(n+1,m) q^{n+1} (q;q)_n ; m=2 is Bala (2), (1)<=>(2) summation by parts.
- A022493 conj 2: certificate W_n = (1+(q-1)n+n q^{n+1})(q;q)_n.
- skip: A330889 (proved 2020), A365847 (depends on conj. identification A260332, pending edit today), A343093 (proved Nov 28), A225114 (reduces to Hanna CF of A006958, not proven here).
## 16:2x more proofs: A203568 N-family (explicit P(N,x), code/a203568N.py), A006958+A225114 (S-fraction via T(j,k) family + Temperley; code/a225114.py),
   A226513 + rows A226515/A226738/A226739/A226740 (Meixner J-fraction + contraction; code/a226513.py). All in proofs.md sections 2, 11, 13.
   A308745 general CF: approximants do not coincide; not solved (code/a308745.py).
## 16:3x Meixner family (section 14): ~20 Bala S-fraction conjectures (A004123 A305404 A354242 A354253 A346982-5 A365555-7 A352117 A365782 A365794 A276371 A365777 A162314 A079641 A195204 A195205 + A226513 rows) all verified (out/meixner.out) and proved via Meixner J-fraction + contraction. A162314 general term in entry is a typo (4n,2n).
## 16:2x sections 15 (A000182/A024283 tangent CF: odd contraction + level-shift identity, code/tangent.py) and 16 (A320591, A090238, A204021; A333561/2 cross-ref) written.
## 16:3x A028362 (section 17, Al-Salam-Carlitz I moments = Rogers-Szego; code/a028362.py, code/asc.py). Summary table added at top of proofs.md.
## Not solved / not attempted: A308745 (CF identity; approximants differ), A125054 (needs A125053 structure), A274052 family (Duchon factor-free words),
   A000657 / A135594 (CF e.g.f., analog of A005799 proved by Fu et al.), A002114 (reduced via Key Lemma to Sum_n p^n (p;p^6)_n - 1, p = e^{-z};
   analytic side is the false theta Sum (-1)^n p^{9n^2}(1+p^{6n+1}); needs Zagier-type strange-identity asymptotics), A005411/2, A208730.
## FINAL (16:3x): deliverable = proofs.md (17 sections, ~60 entries). All scripts in code/, outputs in out/, raw pages in dl/ (untrusted).
