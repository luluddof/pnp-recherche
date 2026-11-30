# G31-A2 notes: ordered Ramsey conjectures 4.13 / 4.22 / 4.32(UB)
Start 15:34 UTC 2026-11-30. Sources in dl/ (untrusted): 2604.16188 (BDSS), 2611.08375 (KPY), 2607.06817.
## Status check (Lit, 2611.08375 Table 1 + Sec 5, v1 5 Nov 2026)
- 4.13 R_ord(MC_a,AP_b)=ceil((a-1/2)(b-1)): OPEN, no matching general LB construction known.
- 4.22 R_ord(K_a,AP_b)=ceil((3ab-5a)/2)-2b+5: OPEN, no matching LB construction known.
- 4.32 R_cyc(NM_2k,MP_l): LB proved (Prop 3.9), UB open. Note 2604 states it as a=2k: k odd -> kl-k+1; k even -> kl-k-l+3.
- Consistency: a=3 both 4.13 and 4.22 give ceil(5(b-1)/2) (MC_3=K_3).
- Known trivial LB: block construction (a-1 blocks of b-1, blue inside, red between) gives R>=(a-1)(b-1)+1.
- AP_n path: (0,n-1,1,n-2,...) ; AP_b starts at leftmost vertex.
## 16:10 KEY FINDING (E, DP-verified t<=12): K3 vs AP_b, b=2t+1 odd, LB construction on 5t-1 vertices
C5 blow-up, blue-cycle classes A-B-C-D-E-A (blue inside classes and between cycle-neighbours; red between non-neighbours => red = C5 blow-up, triangle-free).
Word (vertex order): (CD)^{t-1} CC E^{t+1} (AB)^{t-1}. Longest blue AP = 2t = b-1. => R_ord(K3,AP_{2t+1}) >= 5t = ceil(5(b-1)/2) (matches conj 4.13/4.22 at a=3).
Found by: SAT C5-blowup search (code/c5word.py, c5enum2.py) -> few-run words -> L|E|R structure; lmr.py showed valid (u,v) set is a product: u in {CD,DC}^{t-1}CC, v: most {A,B} words.
Tools: code/apdp.py (DP longest blue AP, cross-validated vs brute force check.py), code/ram.py (SAT encoding, aux reachability vars for AP).
## 16:25 THEOREM (P, proof written below + E check t<=13): R_ord(K3,AP_b) >= ceil(5(b-1)/2) for all b>=3
Construction (t=floor(b/2), eps=2 if b odd else 1): word (CD)^{t-1} C^eps E^{t+eps-1} (AB)^{t-1}, n=5t-5+2eps.
Proof sketch: blue edge types between parts L=(CD..C), M=E^m, R=(AB)^{t-1}: LL, MM, RR, LM(=D-E), MR(=E-A), LR(=C-B). Nested AP edges => type sequence:
LR* then (LL* or RR*), LM* then (LL* or MM*), MR* then (MM* or RR*), or pure. Count in each case (i-th C at L-pos 2i-1, i-th D at 2i,
i-th B from right at R-pos 2t-2i, i-th A from right at 2t-1-2i) gives <= 2t-2+eps = b-1 in every case. Full proof in proof_K3.md.
Code: code/constr.py (word3), code/fam.py.
- Simple extension (insert a blue (b-1)-block red to all) does NOT give MC4 (tested all positions) -> need other idea.
- Table gaps where general constructions would help: K7,AP6 >=36 (conj 39), K8,AP6 >=37 (conj 45), MC9,AP6 >=37 (conj 43), MC10,AP5 >=34 (38) ...

### Full proof (P) of R_ord(K3,AP_b) >= ceil(5(b-1)/2), b>=3
Let t=floor(b/2) (>=1), eps=1 if b even, 2 if b odd; so b-1 = 2t-2+eps. Vertex sequence (left to right):
  L = (C D)^{t-1} C^eps   (|L| = 2t-2+eps; C at L-positions 1,3,..,2t-3 then 2t-1(,2t); D at 2,4,..,2t-2)
  M = E^m, m = t+eps-1
  R = (A B)^{t-1}         (A at R-positions 1,3,..,2t-3; B at 2,4,..,2t-2)
n = 5t-5+2eps = ceil(5(b-1)/2)-1 (check: b=2t+1: 5t-1; b=2t: 5t-3).
Colour uv BLUE iff labels equal or adjacent on the 5-cycle A-B-C-D-E-A; else RED. Red graph = blow-up of complement of C5 (= C5) with
independent classes -> triangle-free (homomorphic to C5).
Blue AP_b = x1<...<xp<yq<...<y1 (p=ceil(b/2), q=floor(b/2)), path x1 y1 x2 y2 ...; every path edge joins an x to a y; consecutive
edges share an endpoint and each edge is nested in the previous one.
Edge types (by parts of endpoints): LL, MM, RR (any labels), LM only D-E, MR only E-A, LR only C-B (all other cross pairs red:
C-E, E-B, C-A, D-A, D-B).
Transitions: an edge nested in an LL/MM/RR edge is of the same type. After LR (C-B): sharing the C endpoint the next edge is (C,y') with
y' in L or y' a B in R; sharing the B endpoint the next is (x',B) with x' a C in L or x' in R (x' in M impossible: E-B red). So LR -> LR|LL|RR.
Similarly LM(D-E) -> LM|LL|MM and MR(E-A) -> MR|MM|RR. Hence the type sequence is T* S* with (T,S) in
{(LR,LL),(LR,RR),(LM,LL),(LM,MM),(MR,MM),(MR,RR)} or pure.
Counting (|AP| = number of vertices):
 pure LL/MM/RR: L is a blue clique (C~D) of size 2t-2+eps=b-1; |M|=m<b; |R|=2t-2<b.
 pure LR: alternates C,B: <= 2|B|+1 = 2t-1. pure LM: <= 2|D|+1 = 2t-1. pure MR: <= 2|A|+1 = 2t-1.
 LR->LL: switch at x_i (edge y_{i-1}x_i is LR, x_i y_i is LL): x1..x_i are C's, y1..y_{i-1} distinct B's so i<=t; the rest of the path
   lies in L at or after x_i, and x_i (>= i-th C) has L-pos >= 2i-1, so <= |L|-2i+2 vertices from x_i on. Total <= 2(i-1)+2t+eps-2i = b-1.
 LR->RR: switch at y_i: x1..x_i C's, y1..y_i B's; the rest lies in R at or before y_i (<= i-th B from right, R-pos <= 2t-2i).
   Total <= i + (i-1) + (2t-2i) = 2t-1 <= b-1.
 LM->LL: x1..x_i D's (i<=t-1), y1..y_{i-1} E's; from x_i on (L-pos>=2i): <= |L|-2i+1. Total <= 2t-3+eps < b-1.
 LM->MM: x1..x_i D's (i<=t-1), y1..y_i E's; from y_i on: <= m-i+1 (y_i <= i-th E from right). Total <= i+(i-1)+(m-i+1)=m+i<=m+t-1=b-1.
 MR->MM: x1..x_i E's, y1..y_{i-1} A's (i-1<=t-1); from x_i on (>= i-th E): <= m-i+1. Total <= 2(i-1)+m-i+1 = m+i-1 <= m+t-1 = b-1.
 MR->RR: x1..x_i E's, y1..y_i A's; from y_i on (<= i-th A from right, R-pos 2t-1-2i): total <= i+(i-1)+(2t-1-2i) = 2t-2.
So every blue AP has <= b-1 vertices. QED. (Numerically confirmed by DP for b<=26 and brute-force checker for b<=8.)
Remark: valid variants found by enumeration: L-part any word in {CD,DC}^{t-1}C^eps; R-part most {A,B}-words with t-1 of each.
## 16:15 Red-join lemma and b=4
- Lemma (P, trivial): if G1 (no red K_{a1}, no blue H) and G2 (no red K_{a2}, no blue H), H connected, then G1 then G2 with all
  cross edges red has no red K_{a1+a2-1} and no blue H. So R(K_{a1+a2-1},H)-1 >= (R(K_{a1},H)-1)+(R(K_{a2},H)-1).
- With G3 (5t-1 / 5t-3) and blue blocks (b-1): K_{2k+1}: k*|G3|; K_{2k+2}: k*|G3|+(b-1).
  vs conj: odd b=2t+1 deficit (t-1)(k-1) [a=2k+1]; even b=2t deficit (t-2)(k-1). => for b=4 (t=2) the conj LB holds for ALL a:
  R_ord(K_a,AP_4) >= ceil(7a/2)-3 (P). (b=3 trivial: 2a-1.) Also a=3,4 for every b: R(K4,AP_b) >= |G3|+b (P) -- check vs conj:
  odd b: 5t-1+2t = 7t-1 vs conj 8t-2 (deficit t-1). So K4 needs better for t>=2 except b=4.
- K4 AP4 SAT min-class witness = C5 blowup word ABACCDE + blue block FFF red to all (confirms join structure).
- Plain SAT K4 AP7 n=22: no answer in 600 s (cadical).
## 16:15 NEW EXACT VALUE (E): R_ord(K3,AP9) = 20  (= R_ord(MC3,AP9); Table 9 had >=20)
 LB: construction above (19 vertices). UB: SAT n=20 UNSAT, kissat404 via pysat, 139 s (code/plain.py K 3 9 20 kissat404). No DRAT cert yet.
## 16:15 MC_a: extremal colourings never contain an all-red isolated blue (b-1)-block (blockpos.py, MC4 b=4,5).
 BUT blue C_{2a-1} blow-ups work: MC4 AP4 min-class witness = blue C7 blowup (ABCCDEEFBG); MC4 AP5, AP7 C7 blowups found (cyc.py).
 t=3 MC4 AP7 word: A BB AAA CCCC DD EEEE GG FF (blue cycle A-B-...-G-A).
 Guess: MC_a: blue C_{2a-1} blowup, word L=(c0c1)^{t-1}c0c0, c2^{t+1}, c3^{t-1}, c4^{t+1}, ..., c_{2a-4}^{t+1}, R=(c_{2a-3}c_{2a-2})^{t-1}.
## 16:25 THEOREM (P + E check a<=8,b<=14): R_ord(MC_a,AP_b) >= ceil((a-1/2)(b-1)) for all a>=3,b>=3 (LB half of Conj 4.13)
Construction: m=2a-1 classes c_0..c_{m-1}; uv BLUE iff classes equal or cyclically adjacent (blue C_m blow-up), else red.
t=floor(b/2), eps=2 (b odd)/1 (b even). Word: L=(c0 c1)^{t-1} c0^eps ; M_k=c_k^{s_k} for k=2..2a-4 with s_k=t+eps-1 (k even), t-1 (k odd);
R=(c_{2a-3} c_{2a-2})^{t-1}. n=(2a-1)t-1 (b odd), (2a-1)t-a (b even) = ceil((a-1/2)(b-1))-1. Code: code/cycfam2.py guessMC.
Proof (P):
 * no red MC_a: parts L<M_2<...<M_{2a-4}<R are blue cliques (L: c0~c1, R: c_{m-2}~c_{m-1}), so consecutive cycle vertices lie in
   different parts; class index lambda is increasing along positions across parts and each red step has 2<=diff<=m-2, so
   lambda(v_a)-lambda(v_1) >= 2(a-1) = m-1 => lambda(v1)=0, lambda(va)=m-1, adjacent classes => v1va blue. Contradiction.
 * no blue AP_b: blue cross-part edges only between chain-consecutive parts (L-M2 via c1-c2, M_k-M_{k+1} complete, M_{2a-4}-R via
   c_{2a-4}-c_{2a-3}) and wrap L-R via c0-c_{m-1}. Nested edges => AP lives in P u Q where (P,Q) = parts of its first edge.
   Same part / M_k u M_{k+1}: blue clique of size <= b-1. (L,M2), (M_{2a-4},R), (L,R): identical to the K3 proof cases. QED.
 (For a=3 this is exactly the K3 construction.)
 New table-9 LBs: MC5,AP9 >=36 (table >=34); MC8,AP7 >=45 (>=42); MC9,AP5 >=34 (>=33); MC10,AP5 >=38 (>=34); MC9,AP6>=43(>=37); MC10,AP4? etc.
## 16:30 Consequences for tables of 2604.16188 (LB improvements; P via theorems above, E via verify_fam.py)
 Table 9 (MC_a,AP_b) new LBs = conj value: (5,9)>=36 [was >=34]; (6,8)>=39 [>=38]; (7,7)>=39 [>=37]; (8,6)>=38 [>=37];
   (8,7)>=45 [>=42]; (9,5)>=34 [>=33]; (9,6)>=43 [>=37]; (10,5)>=38 [>=34]. All other '>=' entries of Table 9 already equal conj.
 Table 15 (K_a,AP_b): C_{2a-1} construction is red K_a-free too (alpha(C_{2a-1})=a-1) => R(K_a,AP_b) >= ceil((a-1/2)(b-1)).
   Red-joins of K3-constructions: K7,AP6 >= 37 [was >=36]; K8,AP6 >= 42 [was >=37]. (conj 39, 45)
 Open: general K_a LB matching conj 4.22 (needs bonus (t-1) per extra a over joins). Andrasfai And(3) blow-up: UNSAT for K4 AP4 n=10.
K3 AP10 n=23 kissat: no answer in 840s
## 16:45 NEW LB (E): R_ord(K4,AP7) >= 23 (= conj 4.22; Table 15 had >=22). Witness wit_K4_AP7_n22.json (22 vertices),
 verified by brute-force checker + DP. Found by SAT with fixed interval parts that are blue cliques, sizes (3,4,5,5,5)
 (code/fixparts.py, runcomps.sh scanning compositions; plain SAT failed in 600 s). Part-constraint makes SAT easy!
## 17:00 K_a exploration log
- And(3) blow-up with sizes (t+1 for i%3==0 else t-1) [clique-weight-feasible, = G3 sizes for And(2)]: UNSAT K4 AP5 (t=2); t=3 timeout 400s.
- 4-part (blue-clique interval parts) colourings: K4 AP5 OK (4,3,4,3),(4,4,3,3),(4,4,4,2); K4 AP6 OK (5,4,5,4),(5,5,4,4),(5,5,5,3);
  K4 AP7: all 4-part UNSAT, 5-part (3,4,5,5,5) SAT (n=22, new LB).
- K4 AP8 n=26: random composition scan 133 comps (36 timeouts @15s) none; targeted 5-part scan running (scanf_K4_8.out).
- No general K_a construction found yet. The C_{2a-1} construction + joins give only ceil((a-1/2)(b-1)) / join sums.
- K4 AP7 with parts (3,4,5,5,5): UNSAT if each part has <=2 or <=3 twin classes (parts2.py) -> extremal not a simple blow-up.
- K4 AP8 n=26 targeted 5-part scan: 91 comps (17 timeouts @30s) none.

## SUMMARY (17:20)
1. Conj 4.13 R_ord(MC_a,AP_b)=ceil((a-1/2)(b-1)): LOWER BOUND PROVED for all a>=3,b>=3 (P; E-checked by DP a<=8,b<=14 and by
   brute-force checker small cases). Construction = blue C_{2a-1} blow-up with explicit vertex order (see 16:25 entry).
   Upper bound still open (true for table values). Improves Table 9 entries (5,9),(6,8),(7,7),(8,6),(8,7),(9,5),(9,6),(10,5).
2. Conj 4.22 R_ord(K_a,AP_b): LB proved for a=3 (all b) [same construction] and for b=3 (trivial) and b=4 (all a, red-joins) (P).
   General a: open; new single values: R(K4,AP7)>=23 (=conj, E witness), K7,AP6>=37, K8,AP6>=42 (joins, P).
   General bound R(K_a,AP_b) >= ceil((a-1/2)(b-1)) (P) and join sums.
3. Exact: R_ord(K3,AP9)=20 (E: LB construction + kissat UNSAT n=20 in 139 s, uncertified).
4. Conj 4.32 UB (cyclic NM vs MP): not attacked (status: LB proved by KPY 2611.08375, UB open).
- K5 AP6 n=25 random comps scan: 177 tried (23 timeouts @20s), none.

## 17:50 REFLECTIVE version (2607.06817 Conj 4.7: R_ref(AP_b, MC_a) = floor((b-1)(a-1/2))): LOWER BOUND PROVED (P), all a,b>=3
Same blue C_{2a-1} chain, but L and R chosen so the word is reversal-invariant up to the automorphism c_i -> c_{m-1-i}
(hence blue AP-free <=> blue reversed-AP-free; red MC_a is reversal-symmetric). code/reflall.py wordR.
 b=2t even:  L=(c1 c0)^{t-1}, M_k=c_k^{t} (k even) / c_k^{t-1} (k odd), k=2..2a-4, R=(c_{m-1} c_{m-2})^{t-1}; n=(2a-1)t-a-1.
 b=2t+1 odd: L = reverse of the length-(2t-1) prefix of (c0 c0 c1 c1)^inf, M_k = t+1 / t-1, R = mirror (c0->c_{m-1}, c1->c_{m-2},
   reversed); n=(2a-1)t-1.  n = floor((a-1/2)(b-1)) - 1 in both cases.
 Proof: red MC_a-free by the same lambda argument. Blue AP: same first-edge confinement; counting per case (even: i-th c1 in L at
 pos 2i-1, c0 at 2i, c_{m-1} in R at 1,3,..; odd: j-th c1 from right of L at r<=2j+1, j-th c0 from right at r<=2j-1, mirrored in R)
 gives <= b-1 in every case (worked out by hand 17:45; e.g. odd LR->RR: i+(i-1)+(2t-2i+1)=2t; pure LR <= 2t).
 E: DP check a<=7,b<=15 (reflall.py), brute-force check a<=5,b<=8 (verify_bf.py) and table instances (verify_refl.py).
 New Table-8 LBs (paper notation R_ref(AP_a,MC_b)): (3,15)>=29 [>=28], (3,16)>=31 [>=28], (4,11)>=31 [>=29], (5,9)>=34 [>=33],
   (6,8)>=37 [>=36], (8,6)>=38 [>=36], (9,4)>=28 [>=27], (9,5)>=36 [>=33]  (all = conjectured values).
 Dihedral analog of 4.13 is not this (dihedral conj 4.8 is proved by KPY).

## FILES
 code/ram.py (SAT enc), check.py (brute-force checker), apdp.py (AP DP), mcdp.py (MC DP), cycfam2.py (ordered MC family guessMC),
 reflall.py (reflective family), constr.py (K3 word), verify_bf.py/verify_bf2.py/verify_refl.py (+ .out), fixparts.py/scan*.sh,
 wit_K4_AP7_n22.json (22-vertex witness).
- 17:46 cross-check of R(K3,AP9)=20 with independent naive encoding (kissat, 840 s): no answer (timeout). So the UB rests on one kissat run with the aux encoding (encoding validated on all known values K3 b<=8, K4 b=4, MC4 b=4, MC5 b=3). Status E (uncertified, no DRAT; drat-trim not installed).
