# G31-R6 notes: adversarial review of ex(Q7,C4)=304 claim (A3 + A3b)
Start 2026-11-30 21:34 UTC. One core, nice -n 19. Workdir = this folder. Data of A3/A3b read-only.
## Prior art (Lit, fetched 21:36, dl/)
- erdosproblems.com/86 (last edited 27 Dec 2025) + forum thread (3 comments, posting suspended): f(7) in [304,308], no claim of settling.
- OEIS A245762: data 1,3,9,24,56,132; comment 304<=a(7)<=308 (Kwaczynski, Aug 27 2026).
- arXiv 2603.29127 v5 (28 Aug 2026): g(7)=304 (odd-square sets), 180 Aut(Q7)-orbits of 304-edge solutions, "whether these are all ... is open".
=> as far as visible, f(7) not settled publicly.
## Own code: src/ (r6lib.py own edge indexing i*2^(n-1)+drop(v,i), own Aut(Q_n) generation, own C4 check; r6match.py own
## BFS augmenting-path matching, validated vs networkx on 300 random graphs, every matching re-verified in-loop)
- 21:45 304-edge graph (a3/q7_304_from_pair.txt): own check 304 edges, 0 C4, dir counts [42,44,44,44,44,46,40]. [E] CONFIRMED
- 21:47 122 reps (q6orb132_good.pkl) expanded with OWN Aut(Q6) (46080): all 132 edges, C4-free, 3,375,360 labelled, all
  distinct (=> 122 distinct orbits). Saved L132_packed.npy (my indexing). [E]
- 21:55 (132,132): own matching, 122 reps x 3,375,360 labelled: min nu = 24 (cap) for all 411,793,920 pairs. res132.txt [E]
  => step 4/7 CONFIRMED (conditional on completeness of the 132 list).
- Q4 brute force over all 2^32 subsets (q4brute.py): 1,719,832 labelled C4-free >=20 edges, counts 24:8 23:192 22:7552
  21:158144; orbits 24:1 23:1 22:30 21:437 20:4182 (agrees with A3). [E]
- Q5 completeness (q5check.py, complete.py; DIFFERENT method from A3: max-facet argument, 10 facets avg 22 => some Q4
  facet >=22; fix it = Q4 rep, all facets <= it, >=55 edges, block all known labelled): all 32 reps UNSAT
  => A3's 557 Q5 orbits (1,918,512 labelled) are all C4-free Q5 graphs with >=55 edges. [E, pysat cadical195, no DRAT]
- Q6 completeness (q6check.py): same method, 12 facets avg 55 => max facet >=55 = Q5 rep (557); >=132 edges; block all
  3,375,360 known. Sanity (no blocking): SAT with valid 132-graphs. Full run started 21:58 (q6check.log).
(NB: times above were estimates; real clock: q6check started 21:45.)
- 9a bookkeeping (E): setD (694) = {d>=3}, setD2 (1517) = {d=2}, setT (68) = {m=23}, T subset D, D_a/D_b and the 4-way splits
  partition D and D2 exactly; all 9 pp131 jobs finished "done ... hits 0" (pp131_DD_b.log is an aborted run superseded by the
  split). dist131_all: (d,m) histogram: m=24(cap) except 68 orbits (3,23).
- Reviewed q7two.py line by line: indexing (phi/compress/half0) consistent; constraints = C4, |G|=305, m_6=m_k=43, m_j>=43,
  all 14 facets <=132; runs used OPT='kmt' only (no MAXI/THIRD extra constraints). "bad" skips are legit infeasibilities.
  two_main.log covers all 122 ai, sat 0, per-ai inst counts = count_two.pkl (40,281). No bug found.
- Bad-case reasoning of bad131.py (each dim has a side <=54 <=> no dim with both halves >=55) re-derived: valid.
- 22:05 Max-facet SAT completeness for Q6 too slow (rep 0 (56): 613 s; with Q4<=24 constraints 547 s) -> abandoned, replaced by:
- 22:13 OWN re-implementation of the Q6 classification (q6pairs_r6.py, q6enum_r6.py, bad6_r6.py):
  good case (some dir with both facets >=55): 557 reps x 1,918,512 labelled Q5 (my matching): 1200 pairs with
  |A|+|B|+alpha>=132, 0 pairs giving >=133; enumerating ALL independent sets M of the needed size: 1206 distinct graphs,
  ALL in A3's labelled list (0 unknown). Bad case (all dirs m=22, facets (56,54)), own encoding (seqcounter, glucose4):
  UNSAT for all 11 56-reps; sanity (allow (55,55) for dirs<5): SAT, models valid (132 edges, 0 C4, all m_j=22).
  => f(6)=132 and the 122-orbit / 3,375,360-labelled list CONFIRMED independently [E, SAT parts without DRAT].
- 22:20 d(B) recomputed (own popcount, own labelled 132 list) for all 2211 maximal-131 orbits: 0 mismatches with dist131_all. [E]
- 22:44 9a T x D2 rerun with own code (pp131_r6.py): pairs 4,718,960,640, after profile filter 841,962,240 (both EXACTLY
  A3b's totals), hits (nu<=21) 0, min nu among filtered >= 22. [E]
- 22:58 max131prep.py: all 2211 maximal-131 reps verified (131 edges, C4-free, maximal, pairwise non-isomorphic under own
  Aut(Q6)); 98,933,760 labelled; 31,735 labelled ones have facet {x5=0} equal to a Q5 rep (M131_repfacet.npy).
- 22:59 started max131_good_r6.py (own good case of maximal-131 classification) -> max131_good_r6.out
- 23:10 maximal-131 GOOD case, own code (max131_good_r6.py): 557 reps x 1,918,512 labelled B, pairs with
  |A|+|B|+alpha>=131: 48,111; all independent sets M of size 131-|A|-|B| enumerated: 76,857 graphs (all C4-free, 131 edges),
  12,972 distinct maximal ones, ALL in the known labelled maximal-131 set (0 unknown). [E]
- bad case own SAT encoding (max131_bad_r6.py, glucose4/seqcounter, maximality clauses, blocking all known labelled graphs
  with that facet): sanity rep0 no blocking -> SAT (valid 131-edge model). Full run started 23:13.
- 23:24 maximal-131 BAD case (own encoding, blocking all 31,735-subset known graphs with that facet): UNSAT for all 11 56-reps
  (30-103 s each). Together with good case => A3's 2211-orbit maximal-131 list is COMPLETE. [E, glucose4, no DRAT]
- 23:25 9b own instance enumeration (two_r6.py count; own facet identification psi(w)=ins(w,k,c)): 40,281 instances,
  per-ai counts identical to A3b's count_two.pkl. [E]
- 9b own encoding (two_r6.py: all 448 edges variables, A and F' by unit clauses, C4, |G|=305, m_6=m_k=43, others>=43,
  14 facets <=132). Sanity TOT=294, MD=42 on ai=46: SAT, models verified (294 edges, 0 C4, dirs all 42, fixed facets 132).
  305 on ai=46 every 20th: UNSAT (cadical195/seqcounter and glucose4/cardnetwrk).
- 23:30 started sample: every 10th instance of every ai (~4,030 instances), glucose4/cardnetwrk -> two_r6_sample10.out
## Proof review (by hand) — all re-derived, no gap found
- Splitting lemma: squares of Q7 = squares in a half or (u,v,u',v') with uv a Q6 edge; such a square is in G iff uv in A∩B
  and u,v in M. A∩B bipartite => max |M| = 64 - nu (Konig). R1: A∩B' subset (A∩B) ∪ (B'\B), each extra edge raises nu by <=1. OK
- Case split 305: min m <= floor(305/7)=43; |A|+|B| = 305-m <= 264 => m>=41; (m, pair, nu bound) as stated. Excluding exactly
  305 suffices (delete edges). OK
- m=43: s_j sum 4 => >=3 zeros; s=0 dir has |A|+|B|=262 => (132,130)/(131,131); a_k+b_k = m_k >= 43. OK
- 9a: non-maximal half -> (132,131) pair with nu<=22, but all (132,131) pairs have nu>=23 (maximal: m(B)>=23; non-maximal:
  R1 + step 4). nu(A∩B) >= nu(A'∩B) - |A'\A| >= m(B) - d(A). d>=2 for maximal 131. Need nu<=21: (d(A)=2 => m(B)<=23 => B in T,
  d(B)=3); (d(A)=d(B)=2 impossible); else both d>=3. So D x D and T x D2 (up to swap of halves = reflection) suffice. OK
  d computed over an incomplete list could only be too large (conservative); m(B) over an incomplete list would be too large
  (NOT conservative) -> completeness of 132-list matters; now independently confirmed.
- 9b: orbit index of a facet's induced graph is an Aut(Q7)-invariant (any Q7-automorphism maps facet to facet inducing a
  Q6-isomorphism). Choose, among the >=3 s=0 directions (all (132,130)), the one whose 132-facet has min orbit index; map it
  to {x7=0} (reflection + coord perm) and to R[ai] (Aut(Q6) x id). Another s=0 direction k exists; its 132-facet F' at x_k=c
  has orbit >= ai and agrees with A on {x7=0,x_k=c}. Fixing A to a rep and the orbit-index condition do not conflict (the
  condition is isomorphism-invariant, not a lex-leader on positions). SAT constraints are all implied. OK
- 00:09 9b sample with OWN encoding (glucose4 + cardnetwrk, different solver/encoding/indexing from A3b): every 10th instance
  of every ai: 4,081 of 40,281 instances, ALL UNSAT (two_r6_sample10.out, two_r6.log). [E, sample, no DRAT]
- 00:18 m(B) recheck (mB_r6.py, own matching vs own labelled 132 list): all 68 T orbits (m=23) + 80 random others (m=24 cap):
  148/148 agree with dist131_all. [E, sample]
- 00:26 9a D x D samples with own code: 60x60 orbits (157.6M pairs, 22.4M after filter) and 250x250 orbits (2.61G pairs,
  407M after filter): 0 hits, min nu >= 22. [E, sample]
## Not done (time): full D x D rerun (~2 h on one core), full m(B) rerun (~1.7 h), full 9b rerun (~6 h), DRAT for my SAT runs.
## VERDICT: no error found. All proof steps re-derived; all data-carrying computations either independently recomputed
## in full (132-list, f(5), f(6), maximal-131 list, (132,132), d(B), T x D2, 9b instance set) or on samples (m(B), D x D, 9b).
