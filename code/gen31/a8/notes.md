# G31-A8: depth-13 sorting networks for n=29..32 (E/Lit)
Start 15:37 UTC 2026-11-30. Budget ~2h30.
## Status check (Lit)
- Dobbelaere list (raw.githubusercontent.com/bertdobbelaere/bertdobbelaere.github.io/master/sorting_networks.html, page updated 2026-11-20): n=29..32 depth 10..14 (odd-even merge). History: no 29-32 depth update (last: 2026-11-20 LB revert; 2026-10-10 27-input redundant CE; 2025-11-07 Wang 27/28 d13). Saved dl/dob/.
- Wang arXiv 2511.04107v2 read (dl/paper/paper.txt). Code wcgbg/sorting-network-n28d13 fetched via raw (dl/repo/, read only, NOT run).
## Method (re-implemented in Python/numpy + pysat)
prefix = symmetric stack of 5-layer prefixes (VV16 outer + inner), greedy symmetric 6th layer (min |outputs|), channel perm to minimize windows, SAT for layers 7..13 with Wang/Codish encoding (oneUp/oneDown, last-2-layer constraints, symmetric vars).
## Code (src/)
- snlib.py (output sets as uint32 bitvectors, numpy), greedy.py (symmetric greedy layer extension, beam K), enc.py (CNF encoding, window opt), solve.py (CEGAR loop w/ pysat, untangle prefix permutation), verify.c (independent bit-sliced 0-1 verifier over ALL 2^n inputs, also reports depth/size), tonet.py.
- Validation: Wang's 28-ch net verified by verify.c (size 159 depth 13). Pipeline test: Wang's first 6 layers (928 outputs) -> my SAT (cadical195, full formula 1.85M clauses) SAT in 211 s -> net28_test.txt verified sorting, depth 13, size 163. (E)
- VV16 5-layer prefix: 83 outputs (Wang's 12-ch best: 34). 32=16+16 stack: 6889 outputs; greedy 6th layer (K=32): 1787 (p32_6.pkl).
- Solver test on 28 test instance (full formula): cadical195 211 s (no halving); kissat404 >240 s; with symmetry halving (keep one of {x, rev(not x)}; valid for symmetric suffix by Wang Lemma 4): minisat22 46 s, glucose4 184 s. CEGAR with 300-output subset: >350 s (worse!) -> use full formula.
- n=32 prefix0 cadical195, CEGAR m0=300: no answer in 520 s.
- beam 5-layer symmetric prefixes (greedy, K=32, sig-dedupe): n=12 best 35 (Wang exhaustive 34), n=14 best 73.
- 16:30 n=32 prefix0 (1787 out, halved 900) minisat22 7-layer full: no answer in 560 s.
- Greedy 7th layer (min size / min max-inversions / min sum-inversions) -> 6-layer SAT: ALL UNSAT in ~3 s, for 32 AND for the 28 calibration (Wang's own 7th layer -> SAT in 2.2 s). => layer-7 greedy useless; 6-layer SAT is fast though.
- 30 via 32 restricted to inputs x0=0,x31=1 (p30r_6: 1699 outputs, halved 856): 7-layer SAT UNSAT in 450 s (minisat22) for best greedy 6th layer. So min-size greedy 6th layer is not reliable for 30/32.
- Added unit fixing: v[d-1] fixed except positions z-1,z; v[d-2] fixed outside [z-4,z+3] (1s move only down; last layer len 1, penultimate len<=3).
- Calibration: my greedy 6th layer on Wang's 16+12 5-layer stack reproduces 928 outputs; 7-layer SAT (minisat22, halving, unit-fixing) SAT in 24 s -> net28_g28_0.json (pipeline reproduces Wang). (E)
- n=32 prefix idx3 (1823): minisat22 TIMEOUT 575 s.
- separate within-group 6th layers for 32: best 2025 outputs (worse).
- 30r idx3 (1735 out, halved ~870): minisat22 TIMEOUT 575 s.
- 18-ch 5-layer beam (K=12): best 252 outputs -> 18+12 stack ~8800 (worse than 16+16). Skipped.
- 17:08 32 idx6 (1877) minisat22 running (log32_6.txt).
- 32 idx6 (1877): UNSAT in 378 s (minisat22).  => VV16+VV16 greedy-min-size 6th layers: 2 UNSAT (30r0, 32/6), 3 timeouts (32/0 cadical-CEGAR, 32/0 minisat, 32/3, 30r3).
- Observation: Wang's 28 6th layer never crosses the middle (all comps within top half or bottom half). Greedy with that restriction for 32: best 2869 outputs (p32_6h.pkl). 17:16 run idx0 minisat (log32h_0.txt).
- 32 half-restricted greedy (p32_6h idx0, 2869 out, halved 1444): UNSAT in 463 s.
- prune.py: derive n-1/n-2.. nets by fixing extreme channels (lo at top, hi at bottom never move); tested 28->27, 28->26 verified.
- 17:23 n=30 = VV16 outer + beam14 inner (p30_6b idx0, 2221 out) minisat run (log30_0.txt).
- 30 (16+14) idx0: TIMEOUT 570 s. 17:33 idx2 (2237, other 14-ch prefix) running.
- 30 (16+14) idx2: UNSAT in 438 s.
## SUMMARY (17:40 UTC) — NO depth-13 network found for 29..32. Status unchanged (UB 14).
All 9 tried 6-layer symmetric prefixes for 30/32: 4 UNSAT (sound only under: reflection symmetry + this fixed prefix + Codish last-2-layer normal form), 5 timeouts (~575 s). 
Pipeline validated: reproduces Wang's 28/13 from scratch in 24 s (net28_g28_0.txt, verified over all 2^28 inputs: size 172 depth 13; derived 27 (t27.txt) verified).
Next ideas: cube-and-conquer on layer 7 (6-layer completions decide in ~3 s, layer-7 greedy by size/inversions is always UNSAT, even on 28); other 16-ch 5-layer prefixes (Wang found 3 symmetric-inequivalent VV16 embeddings); longer runs (>10 min) on timeouts 32/0, 32/3, 30r/3, 30/0.
