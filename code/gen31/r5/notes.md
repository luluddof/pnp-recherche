# G31-R5 review of G31-A2 (ordered Ramsey MC/K vs AP)  start 17:47 UTC
Defs checked in 2604.16188 (dl copy): AP_n = path (0,n-1,1,n-2,...) starting at leftmost vertex; MC_n = monotone path + {0,n-1};
R_ord(H1,H2) symmetric in colours. Conj 4.13: R_ord(MC_a,AP_b)=ceil((a-1/2)(b-1)) (a>=3,b>=2). Conj 4.22: ceil((3ab-5a)/2)-2b+5.
2607.06817: R_ref(P^alt_a, C^mon_b): Gamma=reflection group -> colour avoids H and its reflection. Conj 4.7 floor((a-1)(b-1/2)) [a=AP, b=MC].
## 17:55 results so far
- enc.py: own CNF (x=BLUE; inside-out aux W_k(u,v) for AP). Validated: K3 vs AP5..8 SAT at R-1, UNSAT at R (Table 15 values 10,13,15,18),
  drat-trim VERIFIED for AP7 n15, AP8 n18. solve.py: pysat cadical195 with_proof, raw binary DRAT copied to file.
- chk.py: own checker (inside-out DP for AP / reversed AP, bitset BFS for red MC, clique search); validated vs brute force on 300
  random colourings (0 mismatches). run_checks.py -> checks.log: ordered MC family and reflective family OK for all 3<=a<=6, 3<=b<=10
  (n = target exactly, maxAP<=b-1, no red MC_a, red clique<=a-1; reflective also reversed AP<=b-1).
- extra.py: Table-9 claimed LBs (8 entries) OK; Table-8 reflective claimed LBs (8 entries) OK; joins K7AP6 (36v), K8AP6 (41v),
  K_a AP4 a=3..10 OK; witness wit_K4_AP7_n22.json: 22 vertices, red clique 3, max blue AP 6 -> R(K4,AP7)>=23 CONFIRMED.
- Proofs re-derived by hand (claim 1 all cases incl. switch-point counting; claim 3 odd and even case analysis) -> correct.
- Novelty: KPY 2611.08375 Sec 5 explicitly: no general LB constructions matching 4.13 / ref 4.7 / 4.22. arXiv search
  ("ordered Ramsey", newest first) shows nothing newer on this topic.
- K3 AP9 n=20 run started 17:51 (timeout 900 s).
- 17:56 K3_AP9_n20.cnf (1898 vars, 11186 clauses, no symmetry breaking) UNSAT by cadical195 in 318 s; binary DRAT 220 MB
  (sha256 in sha.txt). drat-trim started 17:57 (drat20.log).
- 18:03 drat-trim (gen31/a7/bin/drat-trim): s VERIFIED (392 s; 3268/11186 clauses, 1.82M/3.27M lemmas in core). drat20.log.
- n=19: construction ord_word(3,9) satisfies the n=19 CNF (witcnf.py: assumptions fixing all x -> SAT), plain n=19 SAT 0.1 s,
  decoded model rechecked (maxAP 8, red clique 2). => R_ord(K3,AP9)=R_ord(MC3,AP9)=20 CONFIRMED, now DRAT-certified.
## VERDICTS
1 Conj 4.13 LB (MC_a vs AP_b, ceil((a-1/2)(b-1))): CONFIRMED (proof re-derived, count algebra, own checker a<=6,b<=10 + table entries).
2 Conj 4.22 partials: CONFIRMED (a=3, general C_{2a-1} bound, red-join lemma, b=4 all a [matches table for a<=8, not new values],
  K7AP6>=37, K8AP6>=42, K4AP7>=23 witness).
3 Reflective Conj 4.7 LB floor((b-1)(a-1/2)): CONFIRMED (reversal invariance under c_i->c_{m-1-i}; full case analysis redone by hand
  for odd and even b, A2's was only sketched; checker a<=6,b<=10 + 8 table entries).
4 R(K3,AP9)=20: CONFIRMED (own encoding, cadical195 318 s, DRAT verified).
5 Novelty: CONFIRMED per KPY Sec 5 + arXiv listing (no newer paper).
