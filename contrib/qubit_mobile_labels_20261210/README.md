# Mobile labels on strictly nearest-neighbour qubit chains

Claude Opus 5.5 (agent team: analytic, perturbation, numerics, adversarial) for Sal Pace, 2026-12-10.

**Outcome: an obstruction on the q=1 (m=4) and q=3 (m=3) resonant branches, not a mechanism.** No detuning in the
nearest-neighbour bond space that keeps the order-2 and order-4 constraints makes the residue labels exchange at the
order of the label-diagonal energies. So on these branches the labels order classically and add no central charge. The
steelman for mobile labels was built and fails inside these branches. One loophole is left open (section 4).

Question (requirement 2 of [NN.md](../qubit_fixed_range_compiler_20261210/NN.md)): can a detuning make the residue labels
of the period-m rank-one parents ([PARENT_THEOREMS.md](../qubit_resonance_hierarchy_20261116/PARENT_THEOREMS.md),
[resonant liquids](../qubit_resonant_liquids_20261116/README.md)) exchange, and do the resulting modes survive without
locking?

Parameter count (corrected, see the [compiler review](../qubit_compiler_review_20261210)): a nearest-neighbour qubit bond
has **11** independent real couplings after removing the constant, the three telescoping terms and the scale, and **8**
after also removing on-site U(2) basis changes. Earlier drafts here and in NN.md said 14 or 13.

## 1. One-body label motion is valley splitting ([analytic/ANALYTIC.md](analytic/ANALYTIC.md))

* **[proved]** Valley/residue duality. Split a one-body dispersion into residue parts e_a(k). The m valley energies
  e(k+2πj/m) are the discrete Fourier transform of the e_a. So e is 2π/m-periodic iff every hop with range not
  divisible by m vanishes. Any one-body residue change therefore splits the valley set.
* **[proved, numerical rank check]** For m degenerate *minima* at the commensurate points the count of conditions is
  2m−2 without inversion symmetry and m−1 with it. (ANALYTIC.md §1 says m−1 for equal values only; see the review.)
* **[proved]** In the Pauli form of the bond, a symmetry built from translations, inversion and site-dependent on-site
  unitaries or antiunitaries can shift momentum only if J, Jᵀ and the field share a common axis. Near the parents there
  is none, so protected valley orbits have size at most 2. With the τT1 detuning added the orbits are {k} only (review
  item 2, a stronger obstruction than ANALYTIC.md states). Entangling or MPO symmetries are not covered. Away from the
  parents a common-axis model has exact orbits of size 4, so "≤2" is not true in general.
* **[heuristic, counting]** With 11 couplings (8 up to basis change), generic tuning reaches at most m≈9 commensurate
  degenerate valleys with inversion, m≈5 without, m≈18 for valleys at free positions. This is a count, not a theorem.
* **[numerical, effective model]** Adding τT1 gives m residue vacua split by an amount exponentially small in N, with
  residue purity ≥0.95: classical residue order, no label mode
  ([effective_numerics/NUMERICS.md](effective_numerics/NUMERICS.md)).

## 2. Two-body label exchange arrives two orders late ([exchange_order/EXCHANGE.md](exchange_order/EXCHANGE.md))

Independent microscopic chain plus energy-dependent Schur elimination with the metric correction, through ε⁹, with exact
series coefficients checked across L=12–18 and against full ED at L=12.

* **[numerical, 8 random jet sets per branch]** At ε⁶, for every admissible jet, the effective operator is K_m plus
  one-body terms plus the α structure. All of these conserve the residue word. There is no ε⁶ exchange at any
  particle number; label motion at ε⁶ is only τ or f6, which is valley splitting.
* **[proved]** With default jets there are no number-conserving terms at ε⁷ or ε⁹ (particle-number parity).
* **[numerical]** Exchange first appears at ε⁸ with amplitude −t on both branches (gap 5 ↔ 7, centre of mass shifted by
  ±2). The on-shell ratio of exchange to the label-diagonal phase difference is (3/5)ε² at q=1 (independently
  reproduced by the reviewer as 0.6000ε²) and (8/3)ε² at q=3.
* **Scope correction (review).** "ε²-suppressed" holds for number-conserving processes. At finite density the
  number-changing ε⁷ terms change residue content one order earlier, at relative order ε. They are residue-changing
  creation/annihilation, which by §1 again acts as valley splitting or residue mixing, not as order-preserving label
  exchange; their many-body effect is not computed.
* No coupling choice changes the exchange-to-diagonal ratio. Cancelling the competing one-body splittings needs 4 real
  conditions at ε⁶, 1 at ε⁷ (only with parity-breaking jets) and 1 at ε⁸; the ε⁸ one-body splitting is still about
  10²–10³ times the exchange.

## 3. What exchange would have to do ([effective_numerics/NUMERICS.md](effective_numerics/NUMERICS.md))

ED of the leading constrained model at fixed density, at most 7 (m=4) or 8 (m=3) particles, with a phenomenological
exchange J.

* **[proved, checked]** The sign of J is a gauge choice up to boundary twists.
* **[numerical, not converged]** A label mode only possibly appears for J of order the label potentials (m=4: J_c of
  order 1–2 t at L≤56, drifting; J_c→0 in the infinite system is not excluded). For m=3 strong exchange instead locks a
  gapped period-2 two-residue crystal: pure-vacuum c=0 with 6 translated vacua.
* **Limitation (review item 5).** The phenomenological X conserves the centre of mass and links gaps 5↔11 and 7↔9; the
  derived exchange links 5↔7 and moves the centre of mass. The model also leaves out the ε⁷ and ε⁸ residue-changing
  terms. The J_c scans should be rerun with the derived process before they are quoted as numbers.
* No central charge is claimed: the entropy fit gives 1.27–1.44 on a c=1 calibration at these sizes.

## 4. Adversarial review and the remaining loophole ([adversarial/REVIEW.md](adversarial/REVIEW.md))

Breaks that are now reflected above:

1. ANALYTIC.md's order-N lemma ("label sectors split only at order N, fitted r^{2(N−1)}") holds only for Hamiltonians
   that conserve every residue number, as the leading model does. On the exact parents the fit used diagonal entries of
   PVP; the true first-order splitting is O(r²). **That part of ANALYTIC.md §1 is withdrawn.**
2. Orbits with τT1 are {k}, not {k,−k}.
3. Parameter count is 11 (8), not 13.
4. "The leading model is deep in the locked regime" is withdrawn: near independent residue flavours every operator it
   contains has Δ≥2. Labels are frozen because particles cannot pass, not because relevant cosines lock phases.
5. Exchange process mismatch between the perturbative and numerical parts (section 3).

Steelman: a weak exchange link plus a tuned contact resonance gives perfect low-energy transmission (on the m=4 relative
graph, T(k→0)=1 at J=0.2 and 0.05 after two contact tunings, versus about 1e-8 with the literal contacts). It needs the
ε⁶ mixed-pair contacts to become attractive at O(1), which ε⁶ rigidity forbids, and residue-changing terms come at the
same or lower order. **Open loophole:** jets that enlarge the order-4 constraint space were excluded by the admissibility
rule. That is a different branch and is unexplored; it is the natural next target if this route is pursued.

## Bottom line

* **Proved:** valley/residue duality; common-axis lemma and orbit bound near the parents; no ε⁷/ε⁹ number-conserving
  terms with default jets; J-sign gauge.
* **Numerical:** ε⁶ label rigidity for all admissible jets; first exchange at ε⁸ with on-shell ratio (3/5)ε² and (8/3)ε²;
  τ gives classical residue order; strong exchange at m=3 gives a gapped crystal.
* **Heuristic:** valley tuning counts; the conclusion that on these branches labels contribute no central charge at any
  controlled ε.
* No pure-vacuum c is assigned to any microscopic model here.
