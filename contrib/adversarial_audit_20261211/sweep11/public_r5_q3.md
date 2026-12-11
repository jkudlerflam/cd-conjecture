# Sweep 11 / a: public-statement fixes, d=4 round 5 FINAL, midrange_scoring q=3 (skeptic agent; scripts in scripts_a/)

Summary: most public fixes landed (items 59, 76), with leftovers; item 70 top-README wording still not fixed. Round 5
survives (T4 negative holds under a wider search). New break: the q=3 "realisable branch" (XL and XS both at J) is not
what the range-8 jet produces; with only the short move XS, two-residue pairing wins at every J tested.

* Item 59: mostly fixed (face no-go reworded; "calibrated tooling" replaced in REPORT and README heading; c=4 now
  "physics level, not exact; fine-tuned"). Leftovers: d4 README row 8 Status column still "exact, conditional"; UPDATES
  l.19 still "adversarially confirmed finite-size precursor"; Numerics body "SU(4) 3.18 (Casimir)" without L-pairs.
* Item 70: not fixed (d4 README ~l.58 "exchange moves ≤ 0 ... i.e. a stoquastic polarised problem").
* Item 76: fixed (restricted to 0 < J ≪ t at incommensurate filling in REPORT §9.246, signs_r4 row 4, hierarchy l.23–24,
  83, d4 README l.66). Leftovers: REPORT l.5025 carries both "[proved + numerical]" and "[recalled + heuristic]";
  hierarchy l.209 "at every J/t > 0"; candidates/r4_hier_tJ.py docstring "any J > 0".
* Item 77: mostly fixed (compass row corrected; uniform fields added, literal-chain claim "[heuristic, tuned]"; T4
  placeholder gone; PC1 corrected in CB0 and README). Gaps: chiral J_L^a − J_R^a terms (allowed since A ≠ B breaks
  reflection) not listed, so the codimension count is unjustified; ATTACK.md l.65 PC1 still (d²−1)² unmarked.
* T3/T4 two-lane road negative: survives within class. Own reimplementation reproduces {2,3,4} stats exactly (1384 mobile,
  0 protected). Wider energies {−2,−1,0,1,2,∞}: 194,400 models, 19,896 mobile, 0 mobile-and-protected. D-run objects: 114
  mobile, 0 hits. Not covered: lane-swap/reflection-breaking energies, non-number labels. Caging cannot add mobility
  for diagonal labels, so "signs do not enter" is right for T4.
* q=3 ring ED reproduced: L=36 J=0.5 E(222)=−2.23934, E(321)=−2.31105, E(330)=−2.28189; L=48 J=0.25 E(332)=−1.37050,
  E(422)=−1.40096, E(431)=−1.36990; stiffness for 321 L·C eigenvalues [0.3473, 0.8691, 3.6066] exact; φ=0.1 changes < 0.1%.
* q=3 realisability: broken. The range-8 jet b†_x b_{x+1} b_{x+6} b†_{x+7} gives only the short move {x,x+5}→{x−1,x+6}
  (construction/direct_summary.json lists only (5,−1,1), (7,1,−1) at ε⁶); the long move spans 10 and appears only at ε⁸.
  Own ED of K6 + Js·XS (XL=0): L=36: 330 lowest at Js = 0.1, 0.25, 0.5, 1.0 (−0.1064, −0.3122, −0.7912, −2.155) vs 321
  (−0.0998, −0.2736, −0.6331, −1.616); L=48 Js=0.25: 440 −0.3771 < 431 −0.3546 < 530 −0.3498. Two-residue pairing wins
  everywhere. direct_summary.json also lists ε⁸ residue-changing two-body terms 0.5–3J (q=3 analogue of K8), unmentioned.
* Wording: "balanced ≈0.06t above winner at J=0.25–0.5" is J=0.5 only (0.022–0.030 at J=0.25); L=72 only 633/444 run;
  N=8, 10 have no exactly balanced content. Item 78 corrections applied in dmrg/NOTES.
* overlap_r6 WIP: no tagged claims. Pre-emptive: manybody/contact.py defines a symmetric tolerance |Γ/J| = 1 though the
  equal-content gapless window is Γ/J ∈ (−2, 0].
