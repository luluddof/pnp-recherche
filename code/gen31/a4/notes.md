# G31-A4 notes: integer SOS formulas [r,s,n], target [10,17,28]   (start 15:34 UTC 30/11/2026)
Dir: this dir; dl/ = arXiv texts (untrusted); bin/ = scripts.
## Lit
- Lynn 1810.05163 App. A table (from Shapiro 2000): 10*16=28, 10*15=28, 10*14=27, 10*17<=29*, 10*18<=29*, 10*19,10*20<=30*, 10*21=30.
  11*17..20 <= 32*, 11*21<=42*, 12*20=32, 12*21<=42*, 13*19<=43*.
- Lynn Prop 6.1: in a (10,17,28) every colour >=3 times (uses no [10,15,27]).
- LMO 1007.2337: twisted group algebra O_n on Z_2^n, f_O cubic; Lemma 4.5: (A,B) multiplicative iff nonzero w in (A+A)∩(B+B) has |w| != 0 mod 4.
  H={e_i, ebar_i} (n=5) Hurwitzian => [10,32,32]; Thm1 gives [10,12,26],[10,16,28]; Thm2 [10,20,30].
- pycryptosat available (native XOR), python-flint 0.9.
## Results so far
- [E] verify.py = exact symbolic expansion checker. LMO constructions reproduced (bin/lmo.py, f_O signs): [10,22,30],[10,16,28],[10,12,26],[10,20,30] verify True.
- gg_sat.py (graded A,B ⊂ Z_2^m, free signs, cadical): finds [10,16,28],[10,20,30] in m=5 instantly (verified).
- [E] graded m=5 (10,17,28): UNSAT for all 3 GL-orbits of the 4 missing colours Z (R4 2.6s, R3a 1.9s, R3b 312s). NB pysat cadical195 has
  no interrupt: solve_limited timer raised exception but solve ran to completion => False is genuine. Fixed scripts to use solve() + timeout.
- gen_sat.py (general, one-hot + cms XOR signs, Lynn normal form): finds (10,16,28) in 41s (verified True). (3,9,10) UNSAT 0.0s.
- [E] graded (10,17,28): m=5 UNSAT (cadical: R4,R3a,R3b; kissat: R4,R3a; R3b kissat >110s), m=6 with A ⊇ basis UNSAT (cadical 1.8s, kissat 2.1s).
  Sanity: m=6 basisA (10,17,44),(10,17,48),(10,17,56) SAT+verified; (10,17,40) UNSAT; (10,16,28) SAT for each m=5 Z-orbit; m=6 basisA (10,16,28) UNSAT.
  [P] dims: span(A)=span(B) (B in one coset of span A, by Lit 10*s values splitting); d>=7 impossible by Harper vertex-isoperimetry in Q_7
  (A ⊇ {0,e1..e7}, Nmin(k)=8,14,19,23,26,28,29 for k=1..7); d=6: covered by m=6 basisA. => NO graded (Yuzvinsky monomial) (10,17,28).
- ext.py: all 17th columns of a given 10x16 colour matrix (propagation). LMO (10,16,28): 0 unsigned extensions with <=29 colours (30: 12, all signable).
- general one-hot cms on (10,10,15) [UNSAT expected] not decided in 280s => general UNSAT search needs much more symmetry breaking.
- rel_sat.py (label-free y-relation + cms XOR) finds (10,16,28) in 65s.
- [E] Enumeration of ALL graded (10,16,28) in Z_2^5 (0∈A,0∈B, 4 missing colours fixed to orbit R4/R3a/R3b):
  gg_enum.py (SAT+blocking) and enum2.py (direct backtracking, no SAT) agree: R4: 152 (A,B), R3a: 48; R3b: (pending).
  EVERY one has 0 seventeenth-column extensions with 28 colours even UNSIGNED (ext.py), and 8 unsigned extensions with 29.
  d=6 graded (10,16,28): m=6 basisA UNSAT. d>=7: Harper. => no (10,17,28) can contain a graded 10x16 block (pending R3b).
- enum2.py (10,17,28): R4 0, R3a 0 (independent non-SAT confirmation of graded UNSAT).
- graded_test.py: gradedness test (GF(2) quotient). Both SAT-found general (10,16,28) (m_gen16.txt, m_rel16.txt) are graded.
- Lit search: Calvillo-Gitler-Martinez-Bernal "Intercalate matrices I: recognition of dyadic type" (Bol SMM 1997) -> non-dyadic matrices exist in general; not read.
- [E] enum2 R3b: (10,17,28) 0 (86s) => graded m=5 UNSAT confirmed by SAT AND direct enumeration for all 3 orbits.
  (10,16,28) R3b: 1920 signable (A,B), all 0 ext with 28 colours (960 have 0 ext even with 29, 960 have 8).
  => [E+P] ALL graded (10,16,28) have no 17th column keeping 28 colours (even unsigned). Hence any (10,17,28) has all 17 of its 10x16 blocks NON-graded.
- viol=1 (first-order rectangle-closure violation) general (10,16,28) via rel_sat cms: UNDECIDED in 750s.
- lmo_sat.py: sign-free SAT for LMO f_O ansatz (Lemma 4.5). d=5: (10,16,28),(10,20,30) SAT+verified, (10,17,28) UNSAT 7s.
  d=6 (11,21,n): Hurwitzian A (A ⊂ H, |H|=12): n=48 found (verified), n=41 UNSAT; free A n=42 undecided 115s.
  gg_sat m=6 none (11,21,41): undecided 150s. => no improvement of 11*21<=42* found (cheap attempts only).
- gen_sat (10,17,28) cms diag=7 allcol mincol=3 (Lit-based redundant constraints) launched 17:07, 760s -> gen17.log
- gen_sat (10,17,28) general cms+Lit constraints: UNDECIDED after 760s (killed).
- [E] graded (10,19,29), (10,20,29): UNSAT for m=5 (I3,P3 orbits of 3 missing colours) and m=6 basisA (<11s each). d>=7: Harper (N(19) in Q7 >29) [P].
  => graded ansatz cannot improve 10*19<=30*, 10*20<=30*.
- graded (11,17,31): m=6 basisA UNSAT 1.0s; m=5 (1 missing colour) undecided 140s -> longer run (kissat) 17:25 -> g11_17_31.log
- graded (11,17,31) m=5 (missing e1) kissat: UNDECIDED 700s. (10,16,28) m=6 basisA kissat UNSAT 0.9s (cross-check).
- sample.sh: (10,16,28) general SAT solutions with diag=1..5 -> gradedness + ext28 (heuristic evidence) -> sample.log
- sampling with diag=1,2 timed out (weaker normal form); stopped. Only 2 general (10,16,28) samples (diag=6), both graded [H evidence only].
## STATUS (17:42 UTC)  — all processes killed
[10,17,28] over Z: OPEN still. Proven here (E/P, modulo Lit values of Yiu's table r*s, r,s<=16):
 (1) no graded (Yuzvinsky/LMO monomial, colour=a+b in Z_2^d) (10,17,28) for any d;
 (2) every graded (10,16,28) (all live in Z_2^5; 152+48+1920 normalized (A,B) over 3 orbits) admits NO 17th column with 28 colours,
     even ignoring signs => any (10,17,28) would have all seventeen 10x16 blocks non-graded (non-dyadic).
 (3) no graded (10,19,29)/(10,20,29) -> graded ansatz cannot improve 10*19,10*20 <= 30*.
Open next steps: decide whether non-dyadic (10,16,28) exist (viol instance undecided 750s); cube-and-conquer for general SAT;
 longer run for graded (11,17,31) in Z_2^5 (would improve 11*17<=32*).
