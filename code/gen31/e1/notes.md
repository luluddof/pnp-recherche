# G31-E1 scout notes (Erdős problems)
Start 2026-11-30 15:07 UTC.
## Sources
- Site: https://www.erdosproblems.com/ (1221 problems). Machine-readable status: https://raw.githubusercontent.com/teorth/erdosproblems/main/data/problems.yaml (saved dl/gh.yaml).
- Status counts (yaml, 2026-11-30): open 526, open(Lean) 44, falsifiable 27(+2 Lean), decidable 7(+1 Lean), verifiable 9, ...
- "(Lean)" suffix = a Lean proof linked (often AI: OpenAI 6 Oct 2026 release, DeepMind formal-conjectures) -> avoid.
- Blog 8 Oct 2026: OpenAI repo claims 25 Erdős problems (3,90,120,138,148,172,174,181,184,293,304,371,416,431,508,551,604,802,821,952,968,970,986,1083,1150).
- export.arxiv.org NOT reachable; arxiv.org/search works.
- Pages of all 569 open/falsifiable/decidable/verifiable problems: dl/pages/N.html ; scan.json = statement+remarks.
## Candidates (in progress)
### Key observation
The forum (https://www.erdosproblems.com/forum/thread/N) shows heavy AI-assisted activity (veljjanoski [Claude], sallerk, Sprite144, etc.) on small cases:
e.g. #151 verified n<=39 (proof claim), #64 cubic bipartite <=62, #273 lcm>=8e6, #203 2D covering searches, #287 bound 3.7e60 Lean, #112 k(3,4)=21, #944 Cayley SAT, #835 Kramer-Mesner.
Literature check essential: #617 r=5 SOLVED arXiv 2610.24484 (Xia-Szeider, Oct 2026) -> drop. #188 lower bound now l_7 (arXiv 2611.14131), upper 6330 (CMXZ26).
### Shortlist so far
- #85 f(49): C4-free graph on 49 vertices with min degree 7? (StijnC 17 Sep 2026: f(48)=8, f(50)=8, f(49) "tough"). Tight local structure from degree-8 vertex (1+8+40). SAT.
- #112 k(3,5), k(4,4) (bounds 34<=k(4,4)<=50, 31<=k(3,5)<=55 by forum).
- #348 (m,n)=(2,3) complete sequences, weak sense (van Doorn strong sense done).
- #902 f(4) Schütte tournaments.
- #634 n=19 congruent triangle tiling (Beeson: 7,11 impossible).
### Further literature/forum findings (all Lit, sources = forum URLs https://www.erdosproblems.com/forum/thread/N or arXiv ids)
- #634: prime N settled (arXiv 2607.23453, Lean, Nov 2026; 19 impossible) -> drop.
- #86: f(6)=132; 304<=f(7)<=308 (forum pawelkwaczynski 27 Aug 2026; Minamoto arXiv 2603.29127 classifies 19,866 released 304-edge sols into 180 orbits, "whether these are all orbits ... open").
- #85: f(49)=8 <=> exists C4-free 49-vertex graph with min deg 7 <=> R(C4,K_{1,42})=50 (Parsons bound n+floor(sqrt(n-1))+2=50). OEIS A006672 known n<=38 (Boza arXiv 2409.12770 v2 2026). Cambie (forum 17 Sep 2026): f(48)=f(50)=8, f(49) "tough". My check (P): a degree-8 vertex forces exact 1+8+40 structure (N(v) perfect matching, each nbr 5 outside, max deg 8).
- #624: 11<=N(4)<=15, n=12 undecided after ~6 CPU-h SAT (chenhaoyu 25 Sep 2026).
- #112: k(3,4)=21; 34<=k(4,4)<=50, 31<=k(3,5)<=55 (islomifaridun 22 Sep 2026).
- #188: lower bound now l_7 unavoidable (arXiv 2611.14131, Nov 2026) i.e. k>=8; upper 6330 (CMXZ26).
- #348: van Doorn: strong sense impossible for 2<=m<n; weak sense (2,3) open; Sprite144 search evidence: no witness.
- #23: no small-case computation found on forum.
### Final ranking -> see report (G31-E1).
## Final ranking (G31-E1)
1 #86 f(7)=ex(Q7,C4) in [304,308]  2 #85 f(49) / R(C4,K_{1,42})  3 #624 N(4) n=12  4 #112 k(3,5),k(4,4)
5 #188 l_8 via SAT  6 #23 small n=3,4 CEGAR  7 #348 (2,3) weak  8 #902 f(4) Schutte  9 #531 F(3) Folkman  10 #273 p-1 covering
Discarded: 617 (solved 2610.24484), 634 primes (2607.23453), 151, 64, 203, 287, 835, 944 (heavily mined).
