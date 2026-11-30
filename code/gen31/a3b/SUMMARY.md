# ex(Q7,C4) = 304 — proof chain (G31-A3 + G31-A3b), status of every step
Labels: P = proof (unreviewed), E = exact computation, E-DRAT = SAT UNSAT certified by DRAT proof checked by drat-trim.

0. Lower bound 304: explicit graph (a3/q7_304_from_pair.txt, copy here), re-checked by an independent 20-line checker
   (src/verify304.py): 304 edges, no C4.  [E]
1. Splitting lemma: Q7 = Q6 x K2 along a direction; G C4-free iff halves A,B C4-free and the matching set M is independent
   in A∩B; best |M| = alpha(A∩B) = 64 - nu(A∩B) (König).  [P]
   R1: nu(A∩B') <= nu(A∩B) + |B'\B| for any B'.  [P]
2. f(5)=56 [Lit, re-derived E by A3]; Q5 orbits with >=55 edges (11 of 56, 546 of 55) [E, two independent methods, A3].
3. f(6)=132 and the 122 Aut(Q6)-orbits (3,375,360 labelled) of 132-edge graphs [E: pairs (SAT-free) + bad case UNSAT,
   E-DRAT (A3)].
4. (132,132) pairs: nu(A∩B) >= 24 for all 122 x 3,375,360 pairs [E, A3, numba matching].
5. Maximal 131-edge Q6 graphs: 2211 orbits. Good case [E, A3 pairs+genmax, SAT-free]; bad case (283 orbits) SAT enumeration
   with blocking clauses: final formulas (base + all blocking clauses) UNSAT by cadical 3.1.0, 11/11 DRAT proofs VERIFIED
   (this work) [E-DRAT]; orbit sets identical to A3's.
6. Case analysis for 305 [P]: min-direction count m <= 43 (sum of 7 counts = 305), |A|+|B| = 305-m, halves <= 132:
   m=41 (132,132) nu<=23; m=42 (132,131) nu<=22; m=43 (132,130) or (131,131) nu<=21. m<=40 impossible.
   (Excluding 305 suffices: a C4-free graph with more edges contains one with exactly 305.)
7. m=41: excluded by 4. [E]
8. m=42: B non-maximal -> contained in a 132-graph -> nu<=23 contradicts 4 (R1). B maximal: m(B):=min_A nu(A∩B) over
   all labelled 132-graphs A is >=23 for all 2211 orbits (68 orbits =23, rest >=24) -> excluded. [E, this work]
9. m=43: all 7 counts >=43, sum 305: slacks s_j>=0 sum 4, >=3 directions with s_j=0, each with facet pair (132,130) or
   (131,131); and a_k+b_k>=43 for every Q6-direction k of a split along such a direction ("profile filter"). [P]
 9a. some s=0 direction is (131,131): both halves maximal (else R1 + 8). nu >= max(m(B)-d(A), m(A)-d(B)) with
     d(X)=min |A'\X| over labelled 132-graphs (d>=2 for maximal X). Remaining pairs: D x D (D: d>=3, 694 orbits) and
     T x D2 (T: m=23, 68 orbits; D2: d=2, 1517 orbits): full pair search with profile filter: 0 pairs with nu<=21. [E]
 9b. otherwise every s=0 direction is (132,130); take two, 7 and k; the 132-facets A={x7=0} and F'={x_k=c} agree on a
     common Q5; choose A = the 132-facet of smallest orbit index (so orbit(F') >= orbit(A)). For every orbit rep A, k,c
     and every labelled 132-graph F' compatible with A (40,281 configurations), the remaining 144 edges must satisfy:
     C4-free, |G|=305, m_7=m_k=43, m_j>=43, facets<=132: SAT (pysat cadical195, kmtotalizer) UNSAT for all. [E, not DRAT]
=> no C4-free subgraph of Q7 with 305 edges => ex(Q7,C4) = 304.
Cross-checks: (132,132) nu>=24 recomputed by dist3 (agrees with A3). DRAT sample of step 9b: 11/11 VERIFIED.
Encoding sanity of 9b (all m_j=42, total 294): SAT, models verified independently (no C4, counts, facets).
Weakest links: steps 1/6/9 are unreviewed proofs (P); 9b relies on pysat cadical195 answers without DRAT for 40,270 of
40,281 instances; the good-case Q6 code (pairs/genmax, A3) has no independent re-implementation.
