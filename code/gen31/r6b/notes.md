# G31-R6b notes: completing R6's sampled checks of ex(Q7,C4)=304 (full runs)
Start 2026-12-01 00:28 UTC. 3 cores, nice -n 19, OMP_NUM_THREADS=1. Workdir = this folder; code in src/ (copies of R6's
r6lib.py, r6match.py, pp131_r6.py, mB_r6.py, two_r6.py with absolute paths; new drivers pp_full.py, mB_full.py, two_full.py).
Logs in logs/ (one line per unit of work; all drivers resumable: rerun the same command, done units are skipped).

## Code review before running
- pp131_r6.py: 'DxD' mode was a random sample (rng.choice). pp_full.py = same loop body, SA = all 694 D reps (d>=3 from
  dist131_all), SB = all 694 D orbits (fully expanded by own Aut(Q6)); profile filter a_k+b_k>=43 all 6 dirs; nu cap 22,
  hit iff nu<=21; every matching verified (check_matching). Log per B orbit.
- mB_r6.py: 'm' mode was T + random sample. mB_full.py = same computation for all 2211 reps vs all 3,375,360 labelled
  132-graphs (Bm132.npy from R6, shape asserted), cap 24.
- two_r6.py: solve mode with every=1 covers all instances of an ai (no early exit). two_full.py: builds the full list of
  40,281 (ai,k,c,i) instances (asserted = 40,281 distinct, per-ai counts = A3b count_two.pkl), calls R6's encode()
  unchanged, glucose4 with_proof=True; DRAT: the exact clause list solved is written (cached text for the C4+cardinality
  part per k, asserted identical to encode()'s output, + the 304 unit clauses), drat-trim -t 5000, files deleted when
  's VERIFIED'.
- DRAT cost test (11 instances): ~0.5-1.4 s/inst with DRAT vs ~0.58 s/inst without (R6 sample avg) -> < 2x, DRAT kept.

## Runs
- 00:33 part 1 started: pp_full.py 0 1 (logs/pp_DxD_w0.log). First B lines identical to A3b pp131_DD_a.log first line
  (31,979,520 pairs, 2,190,848 filtered).
- 00:35 part 2 started: mB_full.py 0 1 (logs/mB_w0.log).
- 00:40 part 3 started: two_full.py 0 3 1 (wid 0 of 3); wids 1,2 to be started when parts 1/2 free a core.
  (11 instances g%4000==0 already done in a timing test, all UNSAT + DRAT VERIFIED, in logs/two_w0.log.)

## 00:41 container restart -> resumed (G31-R6b, 2nd session)
- Logs checked after restart: all lines complete (trailing newline, constant field count), no duplicate units, no hit /
  mismatch / SAT / DRAT failure. tmp/ was empty. pp 242/694, mB 170/2211, two 296/40281 at restart.
- New orchestration (src/chain.sh, src/phase2.sh, src/mkpart.py, src/resume.sh), all detached (setsid nohup):
  phase 1: chain pp = pp_full 0 1 then two_full 1 3 1 (static g%3 split); chain mB = mB_full 0 1 then phase2.sh;
  chain two0 = two_full 0 3 1.
  phase 2 (when mB is done; waits for pp): kills the static part-3 workers, writes part3.pkl ONCE (fixed assignment of
  the remaining instances round-robin to 3 workers; never rewritten), starts chain p0/p1/p2 = two_full W 3 1 part3.pkl.
  two_full.py gained the optional 4th arg (assignment file); otherwise unchanged. Skips any instance already logged.
- RESUME after any restart: `src/resume.sh` (refuses if workers alive; drops a truncated last log line; picks phase 1 or 2
  according to whether part3.pkl exists). Nothing else needed.
- PROGRESS: `cd <this dir>; wc -l logs/*.log; grep -hE ' hits [1-9]| ok 0| res SAT|FAILED' logs/*.log; tail -n2 logs/*.out`
  (two total = sum of two_w*.log lines; target 40281).
- Timing: pp ~2.3 s/B orbit, mB ~2.9 s/rep, two ~1.04 s/instance incl. DRAT -> phase 2 at ~02:30, all done ~05:30 (est.).
- 01:20 PART 1 COMPLETE (E): 694/694 B orbits, total pairs 20,498,872,320, profile-filtered 2,858,199,936, hits 0,
  every filtered pair nu >= 22 (cap 22; minnu=22 on all 694 B lines). = A3b totals exactly (DD_a + setD_b_00..03);
  42/42 cumulative checkpoints of A3b's logs match (src/cmp_pp.py). two_full 1 3 1 started automatically.
