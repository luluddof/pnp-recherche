# G31-A4b notes (start 17:42 UTC 30/11/2026). Task: non-graded signed intercalate (10,16,28)?
Dir: this dir. a4bin/ = copy of A4 scripts. My scripts: *.py here.
Lit table (Lynn 1810.05163 App A via A4 ztab.py): 10*s, s=10..16: 16,26,26,27,27,28,28; 9*s=16 (s<=16).
## Log
- [E] REVIEW: rev_enum.py (own code: A-DFS on |A+Z|<=16, B-DFS with incremental GF(2) sign elimination, own 17th-col backtracking)
  reproduces A4 exactly: R4 152 (A,B) all (ext28,ext<=29)=(0,8); R3a 48 all (0,8); R3b 1920: 960x(0,0), 960x(0,8). (3.8s/0.4s/57s)
  => every graded (10,16,28) has NO 17th column with 28 colours (even unsigned). CONFIRMED.
- [P] review of dims: span(A)=span(B) by splitting (10*s1+10*s2>28 for all splits; 16*r1+16*r2>=32) OK.
  d=6 ALSO by Harper (simpler than A4's SAT): A ⊇{0,e1..e6} => |A+B| >= min closed nbhd of 16 pts in Q6 = 22+16 = 38 > 28.
- [E] small tests of ng_sat.py (label-free + complete XOR witness of non-gradedness): (4,4,10) non-graded found (verified);
  (4,4,8) none (0.3s), (5,5,10) none (14.7s) [solver UNSAT, no certificate]; (6,6,12),(8,8,12) undecided 100s => general UNSAT hopeless.
- [E] 3 invariant classes among the 2120 graded (10,16,28) (mult profile, N_ik profile): R4+R3a (200), R3b (960+960).
- [E] neighbourhood (reps of the 3 classes): delete 1 row/col, 2 rows (all 45), 2..5 cols (sampled) and re-complete with <=28 colours:
  every signable completion is graded (column re-completions = original columns only). Strong local rigidity.
- ng1: ng_sat (10,16,28) minocc nik=2 cms 820s launched 17:58.
- PLAN P(s): every one-col extension (<=28 col) of a graded (10,s,<=28) is graded? If P(s0..15) => any (10,16,28)/(10,17,28)
  containing a graded 10 x s0 block is graded / impossible.  d=5 forced for graded (10,s,<=28), 11<=s<=15 [P, Harper + coset splits].
- ng1 (10,16,28) non-graded witness SAT: UNDECIDED 841s.
- [E] P(15) holds: all graded (10,15,28) (R4 2280, R3a 720, R3b 28800 normalized (A,B)) have exactly ONE extension column (<=28 col): the graded one. => any (10,16,28) with a graded 10x15 block is graded.
- [E] P(14) partial: R4 15960 (A,B), R3a 5040: all signable one-col extensions graded. R3b too slow in python -> C implementation pext.c
- [E] pext.c (C port) reproduces python P(15),P(14 R4/R3a) and the s=16 R3b enumeration exactly; detects non-graded exts at small sizes (4x3 sanity).
- [E] P(15) R3b (C): 28800 all (28,1,1,0). P(14) R3b: 253260 (A,B), 0 non-graded signable exts. => P(14), P(15) HOLD.
- [E] !!! P(13) FAILS for R3b: 430560 non-graded signable one-col extensions of graded (10,13,28) => NON-GRADED signed (10,14,28) EXIST.
  Example ex14.txt / ex14_signed.txt: verified intercalate, 28 colours, signed, SOS identity verify() True, non-graded (icore + A4 graded_test).
  P(13) R4: 69160 (A,B) 0 bad; R3a 21840 0 bad. pext_13.log.
- pext2.c: + completions of each graded base by k pairwise-compatible ext lines to 16 / 17 columns (signable? graded?).
- [E] pext2 10 13 R3b (693s): completions of graded (10,13,<=28) to 16 cols: 7885020 intercalate, 1048320 signable, ALL graded;
  to 17 cols: 6119100 UNSIGNED intercalate (10,17,28) (!), 0 signable. R4/R3a s=13: all exts graded (so completions graded by P(14),P(15)).
  => [E+P] any (10,16,28) containing a graded 10x13 block is graded; any (10,17,28) has no graded 10x13 block.
- [E] s=12 R4 (221252 (A,B)), R3a (70008): non-graded signable exts exist (18792/3888) but NO 4-clique of non-graded exts => no (10,16,28)/(10,17,28) completion via non-graded exts. Full completions R3a s=12 (validation): 115200 signable to 16, all graded; 0 signable to 17.
  (fixed bug: for 26-colour bases two new colours => both labelings of new colours stored)
- [E+P] P_row(9) HOLDS: all graded (9,16,<=28) (d<=5 by Harper on span B; R4 86612, R3a 12012, R3b 539244 (A,B)) have only graded signable row-extensions => any (10,16,28) with a graded 9x16 block is graded. prow9.log
- s=12 R3b part 0/16: 842313 (A,B), 711264 non-graded signable exts, no 4-clique of non-graded exts (199s). parts 1..15 launched 19:08 -> s12_R3b.log
- [E] ex14 base G13 (first 13 cols of ex14): 19 ext columns: 12 signable non-graded + 1 signable graded (pairwise INCOMPATIBLE), 6 unsignable graded (mutually compatible).
  Unsigned non-graded intercalate (10,17,28) example: ex17_unsigned.txt (not signable).
- [E] s=12 R3b all 16 parts done (rc 0, ~205s each): 13,659,930 graded signable (A,B), 11,570,400 non-graded signable exts,
  NO 4-clique (to 16 cols) / 5-clique (to 17) of pairwise-compatible non-graded exts. s12_R3b.log.
  => [E+P] any (10,16,28) with a graded 10x12 block is graded; a (10,17,28) has no graded 10x12 block.
- s13_to15: non-graded (10,15,28) containing graded 10x13? (pext3 ngonly, 2-cliques) launched 19:53 -> s13_to15.log
## STATUS (19:55 UTC)
Key question (non-graded (10,16,28)?) NOT decided. Proven [E+P, modulo Lit values 10*s, s<=16 and Harper]:
 (a) A4's graded results confirmed independently (counts 152/48/1920, no 17th column).
 (b) NON-GRADED signed (10,14,28) EXIST (ex14_signed.txt, SOS identity verified) => gradedness is not automatic near-extremal.
 (c) A non-graded (10,16,28) N must have: every 10x12, 10x13, 10x14, 10x15 column-block non-graded, every 9x16 row-block non-graded.
 (d) A (10,17,28) has no graded 10xs block for s>=12 (and no graded 10x16 by A4).
 (e) unsigned (10,17,28) intercalate matrices exist (6.1M completions of graded 10x13 blocks; ex17_unsigned.txt) -- signs essential.
- [E] s13_to15 (ngonly, 2-cliques): 0 => no non-graded (10,15,28) contains a graded 10x13 block (non-graded (10,14,28) from graded 13-blocks never extend to non-graded 15).
- All processes killed 20:00 UTC. Files: rev_enum.py, icore.py, nbhd*.py, ng_sat.py, pext.c/pext2.c/pext3.c, *.log, ex14*.txt, ex17_unsigned.txt
