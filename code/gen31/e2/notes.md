# G31-E2 scout notes (OEIS + small algorithmic open problems)
Started 15:07 UTC 2026-11-30. Pages saved in dl/ (untrusted data).
Env: kissat/cadical NOT on PATH (pysat? check), python-flint 0.9.0, z3, cbc in ~/.local/bin. export.arxiv.org BLOCKED (403); arxiv.org/abs & /html OK.

## Context (Lit, 2026): small bilinear-complexity problems are being hammered (incl. AI-assisted)
- R_F2(<3,3,3>)=23 (arXiv 2610.11823, Oct 2026, Lean certs); >=22 over Z (2610.01639); >=21 F2 (2609.06725, also R_F3(<2,3,3>)=15)
- Wang 2603.07280: F2 table: <2,3,4> 19..20, <3,3,4> 25..29, <3,4,4> 29..38.
- 2609.14393 (Yang, "with GPT-6"): R_F2(<3,2,4>)=20 and other (2,n,m) bounds.
- => remaining: <3,3,4> F2 25..29, <3,4,4> 29..38 (need big compute; risky). Low rank for us.

## Sorting
- S(n) min comparisons: known n<=18 (Stober-Weiss 2206.05597: S(16)=46,S(17)=50,S(18)=54), S(19)=58 (2007), S(22)=71. Open: S(20), S(21) (? check), n>=23.
- Sorting network depth: optimal known n<=17 ; 2511.04107 (Nov 2025) depth 13 for 27,28 channels (upper bounds).
- Sorting-network DEPTH table (Lit: Wang arXiv 2511.04107v2, 22 Nov 2025, Table 1): tight for n<=17. n=18: 10..11; 19,20: 10..11; 21-24: 10..12; 25,26: 10..13; 27,28: 10..13 (Wang, found in <20 min on Mac mini via reflection-symmetric prefixes 16+12 ch., greedy 6th layer, MiniSat); 29-32: 10..14 (odd-even merge). Web search: no 2026 improvement found for 29-32 or 18.
  => CANDIDATE: depth-13 networks for 29..32 channels (reuse Wang's method; pysat/cadical available). Stretch: 18 ch depth 10.
- Tools: python-sat 1.9.dev24 (cadical etc.), pycryptosat, highspy, PuLP, cbc, z3. kissat binary absent.

## OEIS observations (late Nov 2026: heavy activity, many "changed" entries, sweeps proving "conjectured g.f." e.g. A325686-90 by Jovovic 14-15 Nov 2026)
- counts: "conjecture" 24541 hits; "Conjecture: a(n)" 3627; "empirical g.f." 3961; "conjectured g.f." 321; keyword:more 27095; more+nice 842. Search >100 results needs login.
- A237757 (2*least part = #parts): Bala's conjectural g.f. Sum q^{2(n+1)^2}/prod_{k<=2n+1}(1-q^k) — 2-line proof: fix least part m, 2m parts, subtract m-1... (P, sanity: trivial). Shows many such conjectures are trivial.
- A062714 (perm supersequence): a(10)=83 (J. Davies, Nov 18 2026, github); upper bounds n=11..15 = 101,121,144,169,196 (K. Aman Nov 10 2026). Very active.
- A276661 (distinct subset sums, Erdos #1): a(10)=309 (Dyson 2025 github); a(11)<=594 open (CG optimal?); upper bds n=12..20 (Popov/Sharp 2026). Active.
- A003192 uncrossed knight path: a(10..14) computed (transfer DP, Sponaugle) recently. Active.
- Dobbelaere list (raw github sorting_networks.html, history: 2026-11-20 "Reverting lower bounds for networks with >=13 inputs due to error in proof in [VVoorh72]"; 2025-11-07 depth 13 for 27/28 from Wang). Current: depth n=29..32: 10..14; n=18..20: 10..11; size n=13: 43..45, 14: 47..51, 15: 51..56, 16: 55..60.
- AI-agent platforms with open quests on the same: problemhive.org (S(13) 43/44?), schellingaf.com quest-sorting-networks (claims 27-in 152-CE depth 13, unverified). => competition.
- Selection V_i(n): arXiv 2610.18740 (13 Oct 2026): V_7(16)=28, V_8(16) in {28,29} OPEN; V_5(17)=27; V_6..9(17) <= 29,30,31,31. Lean-verified. Very active.
- Superpermutation n=6: 872 upper; unreviewed July 2026 claim of =872 (superpermutators group). Avoid.
- Ramsey: R(K5,K5-e)=30 (Angeltveit 2602.11459). Ordered/cyclic Ramsey small tables via Kissat (2604.16188, Apr 2026) — gaps remain where Kissat "struggles" on upper bounds; candidate for better encodings/symmetry breaking.
- A034917/A034918 (min/max det of Hankel {-1,0,1} n x n): 12 terms; a(13) conjectured 14929920 (both) assuming Shallit's +-1 conjecture (von Bromssen Jan 2026). Exhaustive 3^25 ~ 8.5e11 with symmetry /8 + incremental det -> C code, hours. Candidate.
- A048285: Bala conjectural g.f. (2017) vs proven g.f. in entry -> q-series identity; proof plausible.
- ORDERED/CYCLIC RAMSEY (strong candidate): Basic-Damnjanovic-Stevanovic-Stosic arXiv 2604.16188 (Apr 2026, Kissat) -> 15 conjectures. Follow-up arXiv 2611.08375 (5 Nov 2026, "New results on cyclic and ordered Ramsey numbers"): confirms 9, 2 already known (JRH 2017), DISPROVES 4.36; STILL OPEN: 
   * Conj 4.13: R_ord(MC_a, AP_b) = ceil((a-1/2)(b-1)), a>=3,b>=2  (no matching general lower-bound construction known!)
   * Conj 4.22: R_ord(K_a, AP_b) = ceil((3ab-5a)/2) - 2b + 5, a>=2,b>=3 (checked vs Table 15: (3,3)=5,(3,4)=8,(4,4)=11,(4,5)=15 OK) (no matching LB construction known)
   * Conj 4.32 upper bound: R_cyc(NM_2k, MP_l) = kl-k+1-(l-2)[2|k]  (LB proved)
   * dihedral analog: arXiv 2607.06817 Conj 4.7 (corresponds to 4.13).
   Tables have many ">=" entries (Kissat could not close upper bounds).
- A237757: Bala's conj. g.f. verified numerically to q^57 with offset 1 and proved (P) by: least part m, 2m parts, subtract m from each part -> partitions of n-2m^2 into <=2m-1 parts. (code/a237757.py)
- La Jolla covering repository (ljcr.dmgordon.org), problemhive.org, bertdobbelaere.github.io: BLOCKED by proxy. github raw OK.
- 5-min SAT sanity (code/ordram.py, naive encoding, cadical195 via pysat — run WITHOUT python -I, pysat is in user site): R_ord(K3,AP4)=8 reproduced (n=7 SAT, n=8 UNSAT instantly); R_ord(K4,AP5): n=14 SAT 0.003s, n=15 UNSAT NOT finished in 120 s -> naive SAT is weak; need symmetry breaking / cube&conquer for '>=' entries. Process killed.
- V_8(16) in {28,29} still open per 2610.18740 (no later result found).

## RANKED LIST (final, 15:25 UTC)
1. Ordered Ramsey Conj 4.13 & 4.22 (+ 4.32 UB) [2604.16188; status 2611.08375, 5 Nov 2026]. Plan: SAT witnesses for small (a,b) -> guess general LB constructions (none known!) -> prove; attempt UB proofs; extend tables w/ symmetry-broken SAT. 3-8 h. Tools SAT+proof(+Lean for small cases).
2. Sorting-network depth 13 for 29..32 channels (Dobbelaere table 10..14 as of 2026-11-20). Port Wang's n28d13 pipeline (github wcgbg/sorting-network-n28d13; C++/Bazel+MiniSat; 20 min for n=28). 3-6 h. Verification trivial (0-1 principle, 2^n inputs). Stretch: n=18 depth 10.
3. OEIS conjectured g.f. sweep (Bala q-series: A048285, A118301, A053253, A113411, A033686, A143062, A292042, A158691, A138265-2nd; plus easy ones). A237757 already proved (P). 1-4 h, high success, low value; competition (Jovovic sweep 14-15 Nov 2026).
4. A034917/A034918 a(13) (Hankel {-1,0,1} det extremes; tests Shallit's +-1 conjecture, conj value 14929920). Exhaustive 3^25 with symmetries + det quadratic in last antidiagonals. 3-5 h, chunked jobs.
5. V_8(16) median of 16 in {28,29} (2610.18740). Search for 28-comparison algorithm (proof-number search) or refute. High risk.
6. A062714 permutation supersequence: improve n=11..15 UBs (Aman, Nov 2026) or n>=16 via local search + exact checker; a(11) exact out of reach. 2-4 h.
7. A004135 / A001212 / A250000(n=21 optimality, MILP) / A094837 more terms - smart exact search. 2-6 h each, moderate.
8. A276661 a(11) (=594? Erdos #1 small case). Dyson's a(10) took 17 machines x 2.5 weeks -> need better pruning. High risk.
9. Matmul/bilinear complexity over F2: <3,3,4> 25..29, <3,4,4> 29..38 (Wang 2603.07280 framework; 25 took 3.5 days x 64 cores). Low for us; field crowded (2609.06725, 2609.14393 GPT-6, 2610.11823, 2610.01639).
10. Sorting network size: S(13) in 43..45 (LB reverted 2026-11-20 due to error in Van Voorhis 1972). Proving 44 needs Harder-style huge search. Low.
Avoid: superpermutation n=6 (unreviewed claims), Dedekind/posets/polycubes (massive compute), small classical Ramsey.
