# Sweep 8 / b: midrange verdict, ALLMIX, SHORTRANGE; range-shrink loophole lemmas and families (skeptic agent; scripts in scripts_b/)

Summary: the midrange README verdict reflects the ε⁷ failure. ALLMIX's "all-m mixing within range 8" depends on a gadget
broken at ε⁷; SHORTRANGE's "R=6 clean" is stale. Loophole Lemmas T, R, O check out with minor wording issues.

* Midrange README verdict: survives. Own Schur for q1_heavy_R8 (L=16): exchange −0.25 at ε⁶; ε⁷ has only N-changing
  terms (max 0.5) and no N-conserving ones, matching README item 3.
* ALLMIX §3–4 "q=1 0↔2 swap at range 7 ⇒ all-m mixing not excluded within range 8": broken. q1_Rprime_swap02_R7 legs
  are order 5, ΔN=0 (breaks grading). L=16: ε⁶ exchange −0.375 (matches); ε⁷ N-conserving residue-changing terms up to
  1.375 (3.7× exchange), e.g. [4,11]→[2,8] spanning 10; spectator hops 1.0 spanning 9–10; ε⁸ terms 11.4 (N-changing),
  6.9. Not removable at range 8. One size only. All-residue winners separated by 0.001–0.05t, below ε⁷/ε⁸ residue terms.
* SHORTRANGE "smallest clean R stays 6": broken (stale; contradicts README item 4; ε⁶-only test; q=1 R=5 shell routes
  never tested at ε⁷). Order ledger (≥ 6, equality iff saturated) survives under A+S. q=3 R=3 "no route": survives as a
  bounded search (rerun with all 6 pairs at pad 10, N ≤ 10, and 2 pairs at pad 14, N ≤ 12: no connection); not a proof.
* Loophole Lemma T: survives (block count; classical {00,01,10} l=2 r=4 deficiency 0.20771; BFGS over Gr(3,4) f_min =
  0.08357 reproduced). Lemma R: survives; freedom is "modulo telescoping a⊗1 − 1⊗a (and identity)", not "modulo one-site
  terms". Lemma O: survives; needs H Hermitian, α ≠ 0 real (stated only parenthetically); commutator 0.256–0.294 (N=3),
  0.149–0.162 (N=4) vs README 0.14–0.28.
* families/ literal Theorem-G on chiral d7/d8 bonds: survives (zero leakage; legal counts 294, 2058, 448; spectra to
  6e-13; legal_only to L=24/28). l∤L rings give negative margins at κ ≤ 1 (−0.91Δ at L=17), inside κ>4 regime. No README.
