# G31-A3 notes: Erdős #86, ex(Q7,C4) in [304,308]
Start 2026-11-30 15:34 UTC. Budget ~3h (until ~18:30).
## Status check (Lit)
- Forum https://www.erdosproblems.com/forum/thread/86 re-fetched 15:34 (dl/forum86.html): 3 comments; posting suspended.
  pawelkwaczynski 27 Aug 2026: averaging 6e <= 14 f(6)=1848 -> f(7)<=308. rafalwrona: lower bounds Q9-Q15. Still open.
- arXiv 2603.29127 v5 (Minamoto, 28 Aug 2026) dl/paper.pdf, paper.txt: g(7)=304 odd-square value, witness 304 by SA;
  ex(Q6,C4)=132 rests on Harborth-Nienborg 1994 (their ILP: HiGHS gap 132 vs 140 after 240s, not closed).
  f(4)=24 (elementary), f(5)=56 (Emamy-K et al.), f(6)=132 (HN94). Open problem 1: their 2 SAT encodings (64512 vars!) +
  symmetry-broken ILP (gap 5.26%) failed for Q7.
## Tools
- cadical binary: scratchpad/gen24/g24d/ext/cadical/build/cadical ; drat-trim: scratchpad/gen24/g24d/ext/drat-trim/drat-trim
## Plan / log
- Method (P): G C4-free in Q_n with e edges; choose dim with min matching |M|<=floor(e/n); halves A,B (Q_{n-1}), WLOG e(A)>=e(B).
  Q7 e>=305: |M|<=43, A+B>=262 -> A in {131,132}, B>=130.  Q6 e>=130: |M|<=21, A+B>=109, A>=55 (f5=56), B>=53.
  Q6 e=132: |M|<=22, A+B>=110 -> A>=55. Q6 e>=133: |M|<=22, A+B>=111, A>=56,B>=55.
  So: classify Q5 orbits with >=55 edges (src/enum5.py, SAT + orbit blocking), then glue (src/glue.py: A fixed = orbit rep,
  SAT over B,M with stabilizer-orbit blocking, canonicalize under Aut(Q6)) -> Q6 orbits with 131,132 edges, and 133 UNSAT.
  Then Q7: for each Q6 orbit A (131/132) solve glue SAT with T=305.
- Raw SAT Q5>=57: UNSAT 6s (cadical195). Q4 orbits: 24:1, 23:1, 22:30, 21:437.
- 15:58 Q5 orbits (glue from Q4 lists; Q5 e>=55: |M|<=11, A>=22, B>=20): 56: 11 orbits, 55: 546 orbits (q5.pkl). Q5>=57 UNSAT.
- Q6 glue-SAT with A fixed was too slow (>15 min for 11 reps) -> replaced by PAIR MATCHING (src/pairs.py, q6pairs.py):
  for A rep and labelled B, max |M| = alpha(A∩B) = 2^{n-1} - nu(A∩B) (König; M must be independent in A∩B since
  square (u,v,u',v') needs A_uv,B_uv,M_u,M_v). Q6 e>=133: A=56 reps x 1.92M labelled B: 0 hits in 52 s
  => ex(Q6,C4)<=132 independently of Harborth-Nienborg (E, modulo correctness of Q5 classification).
- 16:20 Q5 54-list via SAT-glue enumeration too slow (killed). Deficit argument instead:
  Q6 e=132: facets sum 660, max opposite-pair sum >=110; if a dim has pair sum>=111 or (55,55): "good case", covered by
  pairs with A,B in Q5 {55,56} lists. "Bad case": every dim has pair sum exactly 110 and is (56,54): |M_j|=22 all j.
  Bad case handled by SAT glue: A=56 rep, B=54, M=22, pairmax 110 (one test at T=131 was SAT in 33 s -> bad case real).
- matching: pairs.nu_all3 (numba, early stop), ~0.5us/pair. Q6 T=132 good case run: q6pairs132.log -> q6hits_T132.pkl
- 16:44 RESULT (E): Q6 132-edge orbits: good case 122 orbits (q6orb132_good.pkl, all checked C4-free, 132 edges; labelled total 3,375,360).
  Bad case (all 6 dims (56,54), M_j=22): src/bad6.py SAT UNSAT for all 11 A-reps (seconds). Encoding sanity test (allow (55,55)
  for dims<5) recovers exactly the 30 expected orbits, all in the good list. => exactly 122 Aut(Q6)-orbits of extremal graphs.
  Profiles: src/prof.py.
- Q5 54-list via Q4 pairs (gen5.py) too slow (19k orbits after first rep) -> abandoned. q4lab_ge20.npy = all labelled Q4
  C4-free >=20 edges (1,719,832; counts 24:8, 23:192, 22:7552, 21:158144 match SAT orbit enumeration).
- Q7 (132,132) pair search: q7pairs.py, numax 23.
- 16:52 RESULT (E): Q7 pairs (132,132): all 122 A-reps x 3,375,360 labelled B (411,793,920 pairs): NO pair with nu(A∩B)<=23,
  i.e. alpha(A∩B)<=40 always. => any Q7 graph with a (132,132) dim has <=304 edges. => e>=307 impossible: f(7)<=306.
  Reduction for 305/306: only MAXIMAL (non-extendable) 131-/130-edge Q6 graphs matter (nu drops by <=1 per deleted edge):
  need (132,max131) nu<=22; (132,max130) nu<=21; (max131,max131) nu<=21.
- 17:05 Cross-check (E, SAT-free): Q5>=55 orbits recomputed from brute-force labelled Q4 lists + matching (gen5.py 55 11 22 20):
  same 557 orbits (546+11). Bad-case CNFs (cnf/bad6_rep*.cnf) UNSAT with cadical 3.1.0, DRAT proofs proofs/*.drat all
  "s VERIFIED" by drat-trim. Chain for f(6)<=132, 122 orbits, f(7)<=306: only SAT use = bad case (DRAT-certified).
- Maximal-131 enumeration via SAT (max6.py): A=55 rep0 -> 67 maximal 131-graphs in 6 s; A=56 rep0 > 10 min. Too slow overall.
- Next: direct SAT for e=306 per 132-rep A (q7sat.py): B maximal 131, |M7|=43, all |M_j|>=43, facets<=132.
- 17:15 direct SAT q7sat.py (e=306, A=132 rep0, B maximal 131): no answer in 10 min -> abandoned.
- 17:20 Plan for e=306: G with 306 edges => min-M dim |M|<=43, (A,B)=(132,131), |M|=43 => nu(A∩B)<=21; B must be maximal
  (else nu>=24-1). Classify maximal 131-graphs: good case via q6pairs T=131 (42,265 hits, q6hits_T131.pkl) + q6genmax.py
  (exact size, maximality filter) in 2 chunks (genmax131a/b.log); bad case (max pair sum 110 only by (56,54) dims) via
  bad131.py SAT. Then dist.py: d(B)=min |B'\B| over labelled 132-graphs B'; d<=2 => excluded; else full pair check.
- 17:48 maximal 131-edge Q6 orbits: good chunks 1178 + 1311 (overlap possible), bad case SAT 283 -> union 2211 orbits
  (max131_all.pkl). dist.py ../max131_all.pkl 2 21 running -> dist306.log.
- 17:50 dist.py too slow -> dist2.py (resumable, chunks of 300, results appended to dist306_res.txt: "bi eB d minnu";
  minnu=-1 means d<=2 (excluded by d), minnu=22 means nu>21 for ALL labelled 132-graphs A (cap)). Chain of chunk jobs
  0..2400 in background; to resume: run dist2.py ../max131_all.pkl <s> <e> 2 21 ../dist306_res.txt for missing ranges.
  NB "22" is a cap value (nu>=22), not exact.
- 18:18 RESULT (E): all 2211 maximal-131 orbits excluded for e=306 (1517 by d(B)<=2, 694 by full check nu>=22 vs all
  3,375,360 labelled 132-graphs). => NO C4-free subgraph of Q7 with 306 edges => 304 <= f(7) <= 305.
  Caveat: completeness of maximal-131 list uses bad131.py SAT enumeration (283 orbits; blocking clauses, no DRAT).
- Sanity: (132,132) pairs with nu=24 exist; build304.py rebuilt a 304-edge C4-free Q7 graph (checked: 304 edges, 0 C4)
  -> q7_304_from_pair.txt. So the bound alpha(A∩B)<=40 for (132,132) is tight.
- Remaining for 305: cases (132,max131) with nu<=22 [d<=1 excludes], (132,max130) nu<=21 (needs maximal-130 list),
  (max131,max131) nu<=21. (131,131) with a non-maximal half reduces to (132,131).
- All processes killed 18:19.
