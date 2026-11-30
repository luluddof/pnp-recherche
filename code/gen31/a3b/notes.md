# G31-A3b notes: Erdős #86, ex(Q7,C4): certify A3's 304<=f(7)<=305 chain and attack 305
Start 2026-11-30 18:20 UTC, budget ~3h30 (until ~21:50). Files copied from ../a3 (src/*.py, P6.npy, q5.pkl, q6orb132_good.pkl,
max131_*.pkl, q6hits_T131.pkl). A3 files untouched.
## Case analysis for e=305 (P, re-derived)
Split along direction 7: A=G∩{x7=0}, B=G∩{x7=1} (same Q6), M = set of v with (v,0)(v,1) in G. Squares of Q7 not inside a half
are (u,v,u',v') with uv a Q6-edge: need uv∈A, uv∈B, u,v∈M. So G C4-free <=> A,B C4-free and M independent in A∩B;
max|M| = alpha(A∩B) = 64 - nu(A∩B) (König, A∩B bipartite). Sum_j m_j = 305 over 7 directions => min m <= 43; take that
direction, |A|+|B| = 305-m >= 262, |A|,|B| <= 132 (f(6)=132). WLOG |A|>=|B|:
  m=41: (132,132) need nu<=23  -- excluded by A3 (all (132,132) pairs nu>=24) [E]
  m=42: (132,131) need nu<=22
  m=43: (132,130) or (131,131) need nu<=21
(R1) For any C4-free B': nu(A∩B') <= nu(A∩B) + |B'\B|.
  (132,131): B non-maximal => B⊂B' (132) with nu<=23: impossible. So B maximal 131.
  (132,130): B non-maximal => B⊂B'(131), nu(A∩B')<=22 => case (132,131). So only maximal 130 B.
  (131,131): A (or B) non-maximal => (132,131) with nu<=22. So both maximal.
## Task 1: certification of maximal-131 bad case (bad131.py)
- src/cert131.py = bad131.py encoding verbatim + dumps cnf/bad131_rep{r}_base.cnf and cnf/bad131_rep{r}_final.cnf
  (base + all blocking clauses), keys res/bad131_rep{r}_keys.pkl. Re-run 18:23-18:33: same sols/orbit counts as A3's log;
  union of keys == max131_bad.pkl (283), union with good_a/good_b == max131_all.pkl (2211).
- src/drat131.sh: external cadical 3.1.0 on final CNFs + drat-trim (a7/bin). Log res/drat131.log, proofs/*.check
  (drat files deleted after check to save disk). Resume: rerun drat131.sh (skips verified reps).
## Task 2 jobs
- src/dist3.py + src/run_dist.sh (chunks of 250, resumable via res/dist_done_<s>): for each of 2211 maximal-131 B:
  d(B) and m(B)=min over all 3,375,360 labelled 132-graphs A of nu(A∩B) (value 24 = ">=24"). Output res/dist131_<s>.txt
  "bi eB d m nhits(nu<=22)". Hit pickles res/hit_<bi>.pkl would be 305-edge graphs.
- 18:58 Task 1 DONE: all 11 final CNFs (base+blocking) UNSAT by cadical 3.1.0, all 11 DRAT proofs "s VERIFIED" (drat-trim).
- 19:31 (132,max131) DONE (E): all 2211 maximal-131 B: m(B)>=23 (68 orbits m=23 exactly, all with d=3; rest >=24).
  res/dist131_all.txt. => no (132,131) pair with nu<=22 => (132,131) case of 305 excluded. d histogram = A3's.
- Direct SAT (q7sat2.py / q7sat3.py: A fixed, B,M free) too slow (>10 min per A even with profile constraints). Abandoned.
- Q6 T=130 good-case pair hits: 863,708 (vs 42,265 for T=131) -> full maximal-130 classification too heavy; not done.
## Extra constraints in the m_min=43 case (P)
All 7 direction counts m_j>=43, sum 305 => s_j=m_j-43>=0, sum s_j=4; >=3 directions with s_j=0, each with facet pair
(132,130) or (131,131). With split along a s=0 direction: a_k+b_k = m_k >= 43 for every Q6-direction k ("profile filter").
(131,131) case (P): A,B maximal 131; nu(A∩B) >= max(m(B)-d(A), m(A)-d(B)) (R1 with the A' achieving d). Need nu<=21.
  So remaining pairs: both in D={d>=3} (694 orbits) or (d=2) x T (T={m=23}, 68 orbits, all d=3).
  src/pairs131.py: A reps x labelled B with profile filter, nu<=21 search. Jobs: D x D_a (res/pp131_DD_a.*),
  D x D_b split in 4 (src/run_pp_b.sh -> res/pp131_setD_b_0?.pkl). TODO: T x D2.
(132,130) "pure" case: if no s=0 direction is (131,131), all >=3 s=0 directions are (132,130): choose two, 7 and k.
  Then G ⊇ A (facet x7=0, 132-rep) ∪ F' (facet x_k=c, a labelled 132-graph agreeing with A on the common Q5).
  Remaining 144 edges variable -> small SAT (src/q7two.py ai k0 k1 out [TOT]).
- 20:08 (131,131) D x D: 0 hits (res/pp131_DD_a.log, pp131_setD_b_0?.log). T x D2 running (src/run_pp_t.sh -> res/pp131_T_setD2_0?.*).
- q7two.py speed: totalizer/kmtotalizer encodings 5-8x faster than seqcounter. Orbit ordering: A = the 132-facet (among
  the >=3 s=0 directions) of smallest orbit index => F' orbit index >= ai. Total instances 40,281 (res/count_two.pkl).
  ai=0 (809 inst, no ordering) and ai=1 (984) UNSAT.  Chains: src/run_two.sh res/two_chain{0,1}.txt (resumable; done ai
  recorded in res/two_main.log "ai inst n sat s"). Any SAT => res/two_main_<ai>.pkl contains the Q7 edge vector (check!).
- verify304.py: independent check of a3's 304-edge graph: 304 edges, 0 C4 (E).
## Resume
  Check res/two_main.log covers all 122 ai with sat 0; else rerun src/run_two.sh res/two_chain{0,1}.txt.
- 20:39 (131,131) T x D2: 0 hits. => (131,131) case excluded (E, pair computation, SAT-free).
- chain1 started late (20:40) because of a pgrep self-match bug in the waiter. Rebalance: when chain0 ends, run
  src/run_two.sh res/two_chain1_rev.txt (reverse order) on the freed core.
- 21:22 RESULT (E, not DRAT): q7two UNSAT for all 122 A reps (res/two_main.log, 40,281 configurations; per-ai counts
  match res/count_two.pkl; ai 0 run without ordering = superset). => pure (132,130) case impossible.
  => with 9a: m=43 case excluded => NO 305-edge C4-free subgraph of Q7 => ex(Q7,C4)=304. Summary: SUMMARY.md.
- Cross-checks running: dist3 on the 122 132-orbits (re-verify A3's (132,132) nu>=24) -> res/dist132_check.txt;
  DRAT sample: q7two_dump.py ai=46 every 40th instance -> cnf/two_46_*.cnf.
- 21:24 DRAT sample: 11 q7two instances (ai=46, every 40th) UNSAT by external cadical, 11/11 drat-trim VERIFIED
  (res/drat_two_sample.log). Full DRAT of 40k instances (~2 s each) not done.
- 21:30 (132,132) re-check with dist3 over the 122 132-orbits vs all labelled 132-graphs: min nu >= 24 for all (agrees A3).
- 21:31 q7two encoding sanity (q7two_test.py, all m_j=42, total 294): SAT models found; independently checked:
  294 edges, 0 C4, all direction counts 42, all facets <=132, fixed facets = 132. So the constraint encoding is not vacuous.
- 21:32 all processes killed. FINAL: ex(Q7,C4)=304 (E + P, see SUMMARY.md; step 9b not DRAT-certified; P steps unreviewed).
