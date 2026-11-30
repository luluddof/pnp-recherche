# G31-R3 review notes (start 16:43 UTC)
Object: gen31/a1 claim: generic 13 pts in P^6, ker(S^2 I_Z(2) -> S_4) = 2 (expected 1).
Copies of A1 scripts in a1copy/.
## 16:55 computations
- A1 proof.py seed 3, p=1e9+7: CERTIFICATE OK (0.5 s).
- bin/myexact.py (own code; Q-basis of I_Z(2) via fmpz nullspace, products, fmpz rank): k=13 seeds 11,12,13 coords in [-1000,1000]:
  rank 118, kernel 2, h_4(I^2)=92.  k=12: kernel 10, h4=84 ; k=14: kernel 0, h4=105 (IK ok there). => UPPER BOUND generic kernel<=2 [E].
- bin/mycert.py (own re-implementation, different route: F = common column space of pencil, skew N solved from N f=0 directly,
  Jacobian by bilinearity E(P+e_k)-E(P), EXPLICIT Newton/Hensel lift of (c,m) mod p^16 with all 130 eqs vanishing): seeds 5..8 OK.
  span(kappa(m-space)) == full ker mu (2-dim). Pencil members rank 10. Structure: V5's through Z form 6-dim family (tangent 31=25+6),
  the special one carrying extra m's is isolated: fibre tangent 49 = 25 (GL5 orbit) + 2*12 (m1,m2).
- Math check of dominance: at P~ (Z_p point) the 91 selected eqs have independent differentials wrt (c,m) => I smooth of dim 140 at P~,
  ker dpi = fibre tangent (49) => rank dpi = 91 = dim A^91 => dominant (char 0). Correct; irreducibility of I not needed (local argument).
## 17:05 literature (dl/)
- BW 2105.14315 p.13: Conj 2.13 stated for Veronese embeddings of P^n, n>2 ("lose codim many quadrics in each step") [Lit verified text].
  NOTE: qp prediction unaffected (qp(nu2 P6)=14 either way); only stepwise statement fails.
- Scheiderer 1603.05430 Conj 3.8 (= IK Conj 3.25, "misprints, cf 3.20"): (n=7,d=2,s=13): max(91, 210-120=90)=91. Our value 92.
- arXiv search "quadratic persistence": only 1902.02754, 2506.13247 (Han-Jung-Park; codim 3, irrelevant). "Iarrobino-Kanev": 1603.05430,
  2111.05817, 2608.27232. Nothing on (P6,13).
- WebSearch: no hit for counterexample to IK h_2d(I^2), none for (1,7,13,7,1) Gor(T).
## 17:25 more literature
- BIK 1305.0642 §6: naive first-gap bound (6.3) from G_{n,2d}(k); for (7,4): G(13)=-1, G(14)=7 => naive first gap k=14.
  BIK p.19-20 already say "for n>=4 ... the bound given is not going to be optimal ... caused by an overcount in the bound for dim I^2_2d"
  (no example given) and pose Question 6.1 (i) other cases where naive bound correct? (iii) can naive bounds be improved?
  => (7,4,13) is the first EXPLICIT instance (as far as found) answering Q6.1(iii) for (7,4): gap already at k=13. BW Conj 2.13 (2021)
  went the other way (conjectured optimality).
- Landsberg-Ottaviani 1111.4567 Thm 3.1.4 (=IK Thms 4.5A/4.10A): sigma_r(v_4 P^n) component of catalecticant minors only for r<=C(n+1,n)=7
  (n=6). r=13 outside proven range. Equivalent geometric content of finding: catalecticant scheme {rk Cat_{2,2}<=13} in S^4 C^7 has
  tangent dim 92 > 91 = dim sigma_13 at a general point (singular / nonreduced / extra component through it).
- No hit (WebSearch x6, arXiv search) for: IK counterexample, (1,7,13,7,1), 13 points P^6 quadrics, 2-normality of Bl_13 P^6 by |2H-E|.
  Not accessible: IK book LNM 1721 (springer blocked), GGP Math Ann 301 (1995). Marin's (zenodo) notes: Segre only, no Veronese.
- Not an AH reformulation: I^(2)_4 has AH-expected dim 119 (P^6 quartics not AH-exceptional); defect is in I^2 ⊂ I^(2) (codim 1 there).
## Verdicts (draft)
 upper bound E (own exact Q code). lower bound: proof correct (checked logic + own independent certificate incl. explicit Hensel mod p^16).
 (a) CONFIRMED (stepwise conj fails at step 13; qp=14 unaffected). (b) CONFIRMED vs Scheiderer's transcription; IK original wording unchecked.
 (c) CONFIRMED (dim P(Γ)=119 > 118 = dim Σ(Γ) for 13 general real pts in RP^6).
