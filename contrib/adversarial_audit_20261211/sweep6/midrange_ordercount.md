# Sweep 6 / b: qubit_midrange_labels ordercount range-6 gadgets (skeptic agent; scripts in scripts_b/)

Summary: both "clean" range-6 gadgets reproduce exactly at ε⁶, but at ε⁷ they produce one-body residue hops ~30× the
exchange amplitude and N-changing terms, some of range > 8, so no range-6 counterterm restores label conservation.

* Orders 1–5, P2/P4 preserved: survives (q3_block_clean_R6 at L=12, 15: ΔS_k = 0 for k ≤ 4, F4 = F5 = 0; q1_light_clean_R6
  at L=16: own range-6 counterterms reproduce order-4 violation 2.0 and order-5 1.0, cancelled to 3e-15).
* ε⁶ exchange: survives. q=3 {0,5}→{−1,6} amplitude −1/4 at L=15 (−1/2 at L=12 by aliasing); q=1 {0,5}→{−3,4} −1 at
  L=16. Full ED L=12, ε=0.02: −0.4976 vs −0.5000. Order-6 range-6 counterterm (9 operators, max 2.33) cleans offdiag to
  1e-14. Caveat: with N=2 on a ring the cyclic word is unchanged; N ≥ 3 needs larger L.
* Labels at ε⁷: broken. The R=6 jets have ΔN = ±4 at odd order 3 (break N-parity grading); ε⁷ was "not computed".
  q=3 L=15: 1260 N-conserving residue-changing elements (max 8.67), 570 N-changing; one-body hops r=1..5 = 7.67, 1.33,
  2.0, 4.33, 2.67, identical at L=12, 15. Full ED (des Cloizeaux, L=12, ε=0.02): 0→1 hop 7.649 vs 7.667, 0→2 1.335 vs
  1.333. q=1 L=16 with all counterterms: hops 4.39, −3.0, 1.84, 0.67, 0.33; 2112 residue-changing elements (max 6.53).
  The 0→1 hop beats the ε⁶ exchange for ε > 1/30.
* Locality: range-6 translation-invariant fit of the q=3 ε⁷ change leaves residual 1.33 (0.79 at range 7, 8); q=1 2.42.
  Spectator dependence (0→1 hop 7.67 bare, 9.0 with a particle 7 sites away, 5.33 at −6); {1,6}→{0,3} at 4/3 spans 7.
* Translation invariance and literal range: survive (only unrestricted-range terms are the allowed ε⁶ diagonal energies).
* m-scaling: gap. Headline m* ≈ 2R vs bound "fails for m ≳ 2R−5" vs table minima R = 5,6,7,8 for m = 3–6 (m*(6)=5).
  "Proved" for m ≥ 7 rests on a conjectured doubling pattern; "no bounded insertion" ignores shell-propagating processes.
* Grading-preserving gadgets (q1 R=7, q1_heavy_R8) not checked at ε⁷/ε⁸.
