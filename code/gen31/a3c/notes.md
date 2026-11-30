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
