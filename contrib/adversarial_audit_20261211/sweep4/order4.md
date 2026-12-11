# Sweep 4 / b: qubit_order4_loophole team results (skeptic agent; scripts in scripts_b/)

Summary: the headline is a no-go and it holds within NN translation-invariant qubit jets: P4 cannot be enlarged to P2.
Only the 13-line README is broken (it still states the loophole closes by tuning one penalty).

* README "tuning the gap penalty gives P4 = P_{not1,2} on both branches": broken; contradicted by the team's own
  CONSTRUCTION/ANALYTIC/MICROED. Tuning one penalty switches on the other (q=1 ↔ q=3).
* Identity K4|P2 = (2/3)|p−(α²−αβ+β²)|² D3 + |p−(α²+β²)/2|² D4: survives (numerical). Own Schur series at L=12 (5
  trials), L=14 (4 trials), random complex α, β and all order-3 jets: V(3), V(4) match to 1e-10; V(5–7)=0; K3 on P2 ≤ 1e-15;
  three-body pair-additive to 6e-14; S2 smallest eigenvalue on R2 = |α−β|²/2.
* Corollary X3−X4 = −(α−β)²/2 so Π3=Π4=0 forces Π2=0: survives. Full ED L=10 (α=1.3+0.2i, β=−0.8+0.1i, X3 tuned
  to 0): exactly 20 levels at 4.63–4.90 ε⁴ (ε=0.01) → predicted |α−β|⁴/4 = 4.884; 20 = number of P2 states with a gap 4.
* Parameter completeness: survives within class (12 real per bond; 11 free at orders 1–2; p1 inadmissible: S2 gets 97
  negative eigenvalues at p1=0.1). Non-NN, non-translation-invariant jets and other H0 untested (disclaimed).
* Branch ε⁶ resonance at tuned jets: survives (own nested order-6 Schur, L=12/13): q=3 hop-by-3 −128/3; general α,β at
  X3=0 hop-by-3 −57.57; at X4=0 hop-by-4 −1.349; K5 cancelled ≤ 2e-14; no correlated moves at ε⁶.
* Apparent counterexample: grading-breaking jets (a2, b2, p3, v1) give ε⁶ two-body N-changing terms (create at
  distance m next to a particle; p3=0.2: 1.067 at q=3, 0.2 at q=1). This is the known α-detuning structure and keeps
  the cyclic residue word, but ANALYTIC Theorem 2(b) should state its grading assumption.
* MicroED: ε-extrapolation sound (q=1 c8 → 1.00013; q=3 → 42.6658 vs 128/3); only one ring per branch (L=20, 21), so
  L-convergence is a gap; the ε¹⁰ residue-shift (348) overtakes for ε ≳ 0.054. L=20/21 Feshbach ED not rerun.
* ANALYTIC §1.2 tagged [proved] but full proof only for α=−β; general case numerical.
