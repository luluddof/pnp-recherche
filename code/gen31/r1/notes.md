# G31-R1 review notes (adversarial review of G31-A6, Naslund P13 / Karam Q1.3)
Start 16:18 UTC 30/11/2026.
## Reading (16:20-16:40)
- Read proofs.md, notes.md, scripts. Karam 2310.11356 Def 1.1, Q1.2, Q1.3, Ex 3.1-3.4 (local copy).
- Theorem A (d=4): checked by hand, correct. Dichotomy Q>=12|3|4 or >=1|2|34, else Q < 13|24 or 14|23 (partial matching argument): correct.
- Theorem B upper bound formula typo: sum_v [x1=..=x4=v][x5=x6=v] = Delta_{123456}, not Delta_{123|456}; correct one: sum_v ([x1=x2=x3][x4=v])([x5=x6=v]).
- Lemma LLD: checked line by line, correct (F infinite).
- Claim G / Lemma X: checked; fibre-dimension argument correct (components G_m-invariant, closed cone contains 0, fibre over c=0 nonempty, dim >= n-c1'-r1).
- Moves T1, T3', T6, T7: each a valid inequality (details in report).
## Computations (16:40-)
- Ran A6's moves.py (d<=6) and moves2.py (d=6): outputs reproduce claims (d<=5 all OK; d=6 T1+T3' fail 123|456, 12|34|56; with T6/T7 only 12|34|56).
- Independent re-implementation myprove.py (no canonicalisation, ALL 202 P for d=6, all P for d<=5, R=R_max):
  d<=5 (T1+T3'): 0 fails.  d=6 T1+T3': fails exactly the 10 3|3 and 15 2|2|2 partitions. d=6 +T6+T7: fails exactly the 15 2|2|2.
- Hand check of derivation for 12|34: T1 x4 (3|1 types), S1, T1, T1-empty = Theorem A's proof. 123|456: T1 x6, T6(123), base: fatal Q = 12|3456,13|2456,1456|23 (pair blocks in A). OK.
- T7 cyclic triple X=135: e=2=s-1 for all three, checked by hand.
- Own SAT encoding mysat.py (type selectors inside one instance + symmetry breaking, cadical153):
  M:  n=2 k=1 UNSAT, k=2 SAT; n=3 k=2 UNSAT, k=3 SAT.  F5: same.  Sanity: P=12|34,R={13|24}, n=2: k=3 UNSAT, k=4 SAT (=n^2, flattening). 
## Novelty (quick)
- Karam v1 Ex 3.2/3.3 = single slicing; Karam says no simple proof of >= n known. Websearch: no follow-up on Q1.3 found; formal-conjectures issue #8510 (Problem 12 only, Zenodo preprints by others on P12). Mathematika 2024 published version not checked.
- mysat.py: R_max(12|34|56) (28 types) n=3: k=2 UNSAT, k=3 SAT. M n=4 k=3 UNSAT (22s); F5 n=4 k=3 UNSAT (6s).
- sub12.py rerun: reproduces (c) finer statement (drop 33split -> OK; drop 42cross -> OK; T6 irrelevant there).
## Minor corrections found
- Thm B upper-bound formula typo (see above).
- moves2/3.py: T1 loop 'break's after first candidate despite comment; memo cycle-guard may cache spurious failures -> completeness only, soundness unaffected.
- Thm A: "R < {13|24,14|23} is exactly Problem 12" — strictly, it is >= the Problem-12 quantity (e.g. R={13|24} gives n^2).
## Verdicts: 1 CONFIRMED (w/ minor wording); 2 CONFIRMED (Lemma X, LLD, Claim G checked line by line); 3 CONFIRMED; 4 CONFIRMED (n=2,3,4); 5 not found in lit (quick check), Mathematika version unchecked.
16:30 done; no processes running.
