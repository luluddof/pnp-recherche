# G31-A3c: DRAT certification of A3b step 9b (40,281 instances, pure (132,130) case of ex(Q7,C4)=304)
Started 2026-11-30 21:33 UTC. Code: /home/user/pnp-recherche/code/gen31/a3c/src/ (two_drat.py, check_enum.py, run_drat.sh, progress.sh).
Data dir (this dir): /tmp/claude-0/-home-user-pnp-recherche/2d12e629-e6d2-542b-bfc0-8b766f57383f/scratchpad/gen31/a3c

## What is run
- two_drat.py = clause generation copied verbatim from a3b/src/q7two.py with the options of a3b/src/run_two.sh
  (TOT=305, kmtotalizer; ai=0 with seqcounter as recorded in a3b/res/two_main.log line 1; MAXI/THIRD/RELAX off).
  Inputs read from a3b scratch: P6.npy, q6orb132_good.pkl (122 orbit reps), qc.py from code/gen31/a3b/src.
- Each instance: CNF dumped to DIMACS (pysat CNF.to_file), sha256 of the file, solved by cadical 3.1.0
  (scratchpad/gen24/g24d/ext/cadical/build/cadical -q cnf proof, binary DRAT), checked by
  scratchpad/gen31/a7/bin/drat-trim (cnf proof -t 20000). CNF + proof deleted after "s VERIFIED".
- Global id g = position in the enumeration ai=0..121, k=0..5, c=0..1, cand order (same order as q7two.py).
  Worker w of W handles g with g % W == w.

## Pre-checks (done 21:35-21:40)
- dry run (two_drat.py dry): 40,281 instances exactly, 0 "bad" (trivially infeasible, skipped-by-q7two) instances.
- check_enum.py: per-(ai,k,c) candidate counts = a3b res/two_run_*.out for all 1440 logged (ai,k,c) (120 ais;
  ai 0,1 have no per-(k,c) log); per-ai counts = res/two_main.log (122 ais) and res/count_two.pkl. 0 mismatches.
- Byte-exact regeneration: the 11 sample CNFs of A3b (a3b/cnf/two_46_*.cnf, from q7two_dump.py) are reproduced
  identically (cmp) by two_drat.py one (g = 30677 + 40 i, i=0..10).

## Log format (log_w0.txt, log_w1.txt; one line per instance)
  g ai k c hi cnf_sha256 UNSAT solve_wall_s VERIFIED drat_trim_wall_s proof_bytes HH:MM:SS
  (TRIVIAL lines: g ai k c hi - TRIVIAL reason time — none expected, dry run found 0.)
  SAT / solver error / NOT_VERIFIED => worker writes STOP file, keeps files in fail_<g>/ (cnf, proof, outputs), exits.

## Check progress
  /home/user/pnp-recherche/code/gen31/a3c/src/progress.sh
  (counts VERIFIED / other, running workers, STOP file, last lines). Finished when worker0.finished and worker1.finished
  exist and progress.sh shows VERIFIED 40281.

## Resume (after interruption / reboot)
  /home/user/pnp-recherche/code/gen31/a3c/src/run_drat.sh
  Starts the 2 workers detached (setsid nohup nice -n 19), skipping workers already running; each worker re-reads all
  log_w*.txt and skips ids already VERIFIED. An instance interrupted mid-solve is simply redone (tmp_w*/ is overwritten).
  If a STOP file exists the workers refuse to start: investigate fail_<g>/ first.
  To stop: pkill -f "two_drat.py run"
  Resume was tested at 21:43 (kill + restart: workers reported 163 done ids and continued).

## Timeline
- 21:41 run started (2 workers, nice 19). First ~190 instances: mean solve+check ~0.8 s wall, proofs up to ~8 MB.
- 21:43 resume test (kill + restart), see above. Bug fixed before the restart: done_ids() read the wrong log column
  (did not affect any result: it only decides which ids to skip; final audit shows each id logged exactly once).
- 23:49 RUN COMPLETE. Both workers finished (worker0.finished, worker1.finished), no STOP file.

## RESULT (E-DRAT)
- 40,281 / 40,281 instances: cadical 3.1.0 "UNSATISFIABLE" (exit 20) and drat-trim "s VERIFIED". 0 SAT, 0 failed,
  0 trivial/skipped, 0 not done.
- Audit of log_all.txt (= log_w0 + log_w1 sorted by id; sha256 8889b0d4afa6decb630ea5c351da2731c64c51def292be852249ddb7cfdd46d9):
  40,281 lines, ids exactly 0..40280 once each, per-ai counts = dry run = a3b two_main.log / count_two.pkl.
- Wall time: 21:41 -> 23:49 (2 h 08 min) on 2 workers at nice 19. Sum of solver wall time 7,132 s, drat-trim 5,357 s
  (mean 0.31 s/instance); max solve 67.6 s, max check 47.6 s; largest proof 86.9 MB; 10.2 GB of proofs written and deleted.
  (A3b's estimate of ~2 s/instance, ~22 CPU-h, was pessimistic.)
- Input data sha256: P6.npy 02ce684912ebef9426c0ab56efcd5979a77580eee8f30ac5914bad95359f9d51,
  q6orb132_good.pkl 9f9578ef27d6fbe6e07d48a536537c3d6af2d8eea0ee1ab64add0223abaf6468.
- Remark: 40,237 distinct CNF sha256 for 40,281 ids (44 hash collisions = identical CNFs for distinct configurations).
  Checked on 4 of the 44 pairs only (src/dupcheck.py): the two fixed graphs differ only in 12 edges inside the fixed region whose
  squares are fully fixed or already dead, with identical direction/facet counts, so the constraints on the 144 free
  edges coincide. Not an error; each id was solved and checked on its own.
- Archived log: /home/user/pnp-recherche/code/gen31/a3c/drat_log_all.txt.gz
- Scope: this certifies only that the CNFs produced by the q7two.py encoding are UNSAT. The proof that these
  40,281 configurations cover the pure (132,130) case, and that the encoding models it correctly, is a separate
  question (G31-R6 review). The ai=0 CNFs use seqcounter (as A3b's run did), all others kmtotalizer.
