# G31-R4 notes — adversarial review of G31-A6b (proofs.md sec 0-8)
Start 17:36 UTC 30/11/2026. Budget ~2h (until ~19:30).
## Reading done 17:40. Plan: hand-check KF, Thm1, Thm3 (own check), Thm4/5, exactlb rules, Lemma S, W-reduction; SAT n=2,3.
## 17:45 Hand checks (details in final report)
- KF (i)-(iv): OK. Thm1: all flattening bounds recomputed by hand (A<=pn,B<=pq,C<=qn; q=n-pt>=p); AM-GM step OK.
- Prop2 (a)-(e): each slicing/flattening recomputed by hand OK.
- Lemma W reduction, W1 (F- and G-version), W2 (relabel 3->1,4->2,5->6,6->5 maps W1 structure to W2): OK.
- Lemma S: OK (V is graph of a function since 2rho<n; Galois+integral closure; homogeneous h; zero of h for m>=2).
- Sec 5 (b^2+b+1)rho<n: OK (no closure needed).
- Thm4: hand proof that EVERY admissible Q with 3,4 together has a kill block of the stated form (case analysis). Support lemma OK.
## 17:55 computations
- myrmax.py: d=6 |adm|=198, |Rmax|=28, exactly 6 types with flat>p^2 = the 6 crossing types, each with a cost-p kill (order 12,34,56). Thm3 table CONFIRMED. check_rmax2.py rerun: same.
- myd78.py: d=7 |Rmax|=60; ALL 198 admissible Q with 3,4 together have a kill of the stated form (cost<=p^2); in Rmax there are 28 such (proofs.md says 32: typo). check_d7 rerun: 14+14=28.
  d=8 |Rmax|=120: 100 with flat<=p^3, 20 killable with source cost <=p^5, none bad. Matches.
- exactlb n=5,6,7 rerun: no survivors. exactlb2 n=8: all refuted; n=9: survivor (2,2,2,1,1) only.
- verify_cert.py: independent checker of every exactlb certificate n=6..9 (codims, order, dims, flattening sum<target): all pass. W-rule cases n=8: (1,2,2,1,1),(2,1,2,1,1) W1; (2,2,1,1,1) W2.
- sat_f2.py (own encoding, Cadical, per type-multiset): n=2 k=1 UNSAT, k=2 SAT {AA,BB,CC,DE}; n=3 k=2 UNSAT, k=3 SAT {AAA,BBB,CCC}; n=4 k=3 UNSAT all 35 multisets.
- sanity_refute.py: exactlb.refute does NOT refute realisable vectors (n,0,0,0,0),(0,n,..),(0,0,n,..),(0,0,0,n^2,0),(0,0,0,0,n^2),(n,0,m,0,0),(0,n,m,0,0), n=2..7: OK.
- hand-checked certificates: n=6 (1,1,1,1,1) 51<54; n=7 (1,1,1,1,1) 58<60, (1,1,2,1,1) 3<4; n=8 (1,1,1,1,3) 82<84, (3,1,1,1,1) 3<4.
- kfgen2 '12|34|56' grid 4 rerun: 1/2, X={2,4,6}, all dims n^{1/2}, kills = the 6 crossing types. OK.
- d=7 log grid 6: 1/3 with dims (0,2/6... ) consistent with Thm4.
## Minor corrections found
- proofs.md 3b: "all 32 such types" -> 28 in R_max(12|34|567) (198 among all admissible); harmless.
- Thm5: "p = floor(n^{1/6})/2" should be floor(n^{1/6}/2); constants not spelled out (t < 8 n^{1/6} => total codim < n/4 works).
- "limit of the method" statements are grid-LP (N), not proofs.
- n=6 SAT over F2 for (1,1,1,1,1) running (sat_n6.py).
- sat_n6 (n=6, types A,B,C,D,E once each, F2): no answer within 290 s (timeout) -> inconclusive.
- sat_n5.py: n=5 k=4 UNSAT for all 70 type multisets over F2 (234 s) -> consistent with Prop2 (Rrk_F5=5 at n=5).
- exactlb KF-only rerun: n=8 survivors (1,2,2,1,1),(2,1,2,1,1),(2,2,1,1,1); n=9 (1,3,2,1,1),(2,2,2,1,1),(2,3,1,1,1); n=10 (2,2,2,1,1) at k=8. Matches.
## VERDICTS (17:52): 1 CONFIRMED; 2 CONFIRMED; 3 CONFIRMED; 4 CONFIRMED w/ minor corrections (32->28; constant notation in Thm5);
## 5 CONFIRMED (n<=8; n=2..5 also by own F2 SAT; n=6 SAT inconclusive); 6 CONFIRMED (Lemma S, Sec5, W-reduction).
No processes running.
