# G31-A7 — Erdős #85, f(49) (start 2026-11-30 15:37 UTC)
## Definitions (from erdosproblems.com/85, saved ../e1/dl/pages/85.html)
fE(n) = min k s.t. every n-vertex graph with min degree >= k contains C4.
R(n) := R(C4,K_{1,n}) = least N s.t. no N-vertex C4-free G with delta(G) >= N-n.
fE(49)=8 <=> exists C4-free G on 49 vertices with delta>=7 <=> R(C4,K_{1,42}) >= 50 (=50 by Parsons bound n+ceil(sqrt(n-1))+1=50).
fE(49)=7 otherwise; then fE(49)=7 < fE(48)=8 (local counterexample to fE(n+1)>=fE(n)); equivalently R(42)=R(41)=49.
## Literature (Lit)
- Boza arXiv 2409.12770 v1 (2024) / v2 (12 Jun 2026), TeX source dl/src/C4vsStar.tex: table gives R(39)<=46 [WuSR], R(41)=49, R(42)<=50, R(43)=51, R(44)<=52, R(45)=53, R(46)<=54, R(56)<=65 (in v2 the '<=' glyph was mistyped as '/'; v1 shows '≤'). So R(42) in {49,50} OPEN as of Jun 2026. OEIS A006672 stops at n=38 (accessed via scout copy).
- Erdős #552 page: ZCC17 speculate R(n) in n+ceil(sqrt n)+{0,1} for all n.
- arXiv search (C_4 versus star etc.): nothing newer than Boza v2. DS1 (combinatorics.org) unreachable from sandbox.
- Forum #85: Cambie 17 Sep 2026: fE(48)=fE(50)=8, fE(49) 'tough', colleague's computation too long.
## Structure (P)
G 49 vertices, C4-free, delta>=7: degree sum parity => some vertex deg>=8. deg-9 impossible (9 nbrs need >=46 outside >39). deg-8 vertex v: N(v) induces perfect matching, each u in N(v) has degree exactly 7 with 5 nbrs in N2, blocks A_u (|A_u|=5) partition the other 40 vertices; w in A_u: <=1 nbr inside A_u, none in A_{partner(u)}, <=1 in each other block A_j -> deg_N2(w) in {6,7}.
## Side findings (E, 15:45)
- HS minus a pentagon (C5): 45 vertices, delta=6, girth 5 (scripts/deletion.py, check OK) => R(C4,K_{1,39}) >= 46. With Boza table upper bound R(39)<=46 [WuSR] => R(39)=46 (P/E; trivial, maybe known in DS1 which I could not read). Equivalently fE(45)=7.
- Deletion only from ER_7 (57 vtx): delta>=7 subgraphs exist for N=56,54,52, NOT for N=55,53,51,49 (UNSAT). ER_8: delta>=8 for N=65,63,66..72; N=64,62 UNSAT.
- ER7 minus vertices plus added edges (no removal): N=55,53,51 UNSAT (er_add.py). With <=6 removed edges + adds, N=55 SAT (sol_er7_55_7_R6.txt) -> reproduces R(48)>=56 (ZCC). R<=2: UNSAT.
## Main encoding (scripts/enc49.py, generalized scripts/encd.py, d=8)
root v=0, N(v)=1..8 matching, blocks A_u size 5; 680 edge vars in N2 (no partner-block edges); <=1 nbr per block; C4 within N2 via pairwise 4-clauses on common nbrs; degree: at most 1 of 7 slots empty; redundant: full (deg 8) vertices independent.
WLOG (P): each block has >=2 perfect matchings to non-partner blocks (sum of 6 matchings >=26). Fix A1-A3 perfect (a_k~b_k). Case i: A1-A5 perfect; case ii: A1-A4 perfect. Lex-leader (X >=lex sigma X, same var order) for consecutive transpositions in free blocks + diagonal transpositions on fixed-matched blocks.
Sanity d=6 (25 vtx, delta 5; known UNSAT since R(C4,K_{1,20})=25): cases i, ii UNSAT instantly.
## Runs (16:00-16:25)
- Monolithic case i (cnf_i.cnf, cadical195): timeout 600 s.
- Relaxed sanity (slack=2, deg>=6): SAT, solution verified C4-free by verify.py (encoding produces genuine graphs). d=6 analogue (25 vtx) all cubes UNSAT in <1 s (consistent with known R(C4,K_{1,20})=25). Note pattern: q^2 vertices, delta q, q=3,5 impossible (R(q^2-q)=q^2); q=7 is our question.
- Counting lemma (P): per block i: k_i + 2 m_i >= 6 (k_i=#perfect partner blocks, m_i=#internal edges <=2); k_max=2 => all m_i=2, no full (deg-8) vertex in N2 (a=1).
- Cube scheme (scripts/cubes.py): block 1 = block with max k; S = its perfect-partner set (8 orbit reps), then sequential labelling of the other blocks by first perfect labelled partner. 6661 cubes. Many trivially UNSAT, but cubes with a fully labelled spanning tree and only diag-S5 residual symmetry are HARD (>5-10 min each; e.g. #2040, #2041, #450). Monodromy refinement (refine.py: fix a non-tree perfect matching to a conjugacy-class rep): pi=id 34 s, pi=(12) >3.5 min.
- k_max=2 scheme (k2.py): 12 classes of 2-factors of CP(4) under hyperoctahedral group; 294 cases; cases with fixed point monodromy on 4-cycles UNSAT instantly; (123)(45)x(123)(45) hard.
- Conclusion so far: complete UNSAT proof not reachable in my budget with this encoding.
- Lit: www.cs.rit.edu and www.combinatorics.org not resolvable from sandbox (WuSR paper, DS1 unread). Boza Remark 12 claims f(n)>=n+ceil(sqrt n) for n<=82, i.e. f(39)>=46 implicitly, table says <=46; HS-C5 witness confirms f(39)>=46 explicitly (E).
## Final runs (16:30-17:24)
- k_max>=4 and >=5 cube families also contain hard cubes (#6196, #6614 >5 min). kissat404 on cube 2040: >5 min; full diag-S5 lex-leader (119 elements): >5 min.
- Prescribed automorphism searches (autsearch.py, 49 vtx, delta 7, Delta 8): UNSAT for cyclic sigma of type Z7 (7 fixed pts), Z5 (4 fixed), Z7 (14 fixed, 22 s), Z3/Z6/Z12/Z16/Z24 with 1 fixed pt (trivial: fixed vertex degree); timeouts (150 s/110 s) for Z7 free, Z8 1 fixed, Z4 1 fixed, Z3 4/7 fixed, Z5 9 fixed.
- CERTIFIED (E, DRAT): ER_7 minus 8 vertices plus arbitrary added edges (no ER edge among kept vertices removed) never gives a 49-vertex C4-free delta>=7 graph: er_add_7_49.cnf UNSAT in 205 s (cadical195), proof er_add_7_49.drat (96 MB), drat-trim 's VERIFIED' (drat_er49.log, 123 s).
- Near-ER7 with <=12 removed edges (49 vtx): timeout 540 s. 53 vtx with <=10 removed: timeout.
- Cube totals: v1 363 UNSAT, v2 137 UNSAT, v3 8, v5 1, k2 32, refine 1 (all UNSAT); hard unfinished cubes listed by START lines. Problem NOT resolved.
- Witness files: hs_minus_C5_45.txt (45 vtx, delta 6, C4-free), sol_er7_55_7_R6.txt (55 vtx, delta 7).
- All my processes killed 17:24.
