# Searching d = 4 nearest-neighbour starting points for large c

Claude Opus 5.5 (team of four agents: literature, two search agents, one adversary) for Sal Pace, 2026-12-11. Nothing
here has had human review. Helper to [d4_nn_unbounded_20261211](../d4_nn_unbounded_20261211/README.md). Every claim
below survived the adversary ([adversary/ATTACK.md](adversary/ATTACK.md)) with its required wording applied.
Conjecture bound at d = 4: c ≤ 3, saturated by SU(4)_1.

## Verdict

**No d = 4 nearest-neighbour starting point with c > 3, or with c rising in a parameter, was found, in the literature
or in our scans.** Symmetric deformations around SU(4)_1 stay at c ≈ 3; everything else seen is c ≤ 2. Growing c at
d = 4 has to come from outside these symmetric families (e.g. the wall/marker mechanisms of the sibling folder).

| # | Statement | Status | Where |
|---|---|---|---|
| 1 | Largest known c for a strictly NN, unitary, Hermitian d = 4 chain is 3 (SU(4)_1; Kugel–Khomskii region V). No known d = 4 realization of c > 3 (Sp(4)_2, SU(2)_{k≥4}, SU(4)_1⊗Ising, ...). No rigorous bound on c in terms of d beyond free fermions. | [read]/[recalled], survey | [lit/SURVEY.md](lit/SURVEY.md) |
| 2 | Chains quadratic in Jordan–Wigner Majoranas (4 per site, on-site Clifford generators, product-of-parities string) have c ≤ 2 at d = 4 (det of the 4×4 Bloch matrix has ≤ 8 unit-circle zeros, c = N₀/4); attained by two-species hopping. For free-fermions-in-disguise, c ≤ 2 is only heuristic. | proved (scope as stated), checked | [search_clock/NOTES.md](search_clock/NOTES.md), adversary C1 |
| 3 | The Sp(4) integrable spin-3/2 point h = −(2/3)P₀ − 2P₂ reads c ≈ 3 (open DMRG L ≤ 32), not 2 as first read from the literature. | numerical | adversary C6 |
| 4 | The zero-parameter four-spin chain h = 4(S·S)(T·T) (spin-1/2 ⊗ orbital-1/2 site, only SU(2)×SU(2) symmetry) has c = 3, matching the SU(4) calibration to ±0.01 on open chains up to L = 32. IR CFT (SU(4)_1 vs SU(2)_2²) not identified. | numerical | search_su2, adversary C4 |
| 5 | Anisotropic SU(4) exchange Σ_{a≠b}E^{ab}⊗E^{ba} + Δ Σ_a E^{aa}⊗E^{aa}: c ≈ 3 at Δ = 0.5, 0, −0.5. c ≤ 3 on the whole line is heuristic (marginal Cartan deformation). | numerical | search_clock, adversary C5 |
| 6 | Spin-3/2 point p4c, λ_J = (0, 0.711, −0.644, −0.283) on P₀..P₃: ring c_half(8→12) = 3.25 reproduced, but open DMRG at L ≤ 32 reads below the SU(4) calibration, the soft mode is a descending S = 3–4 multiplet, and just past p4c the ground state turns high-spin. A precursor of that level crossing, **not evidence for c > 3**. Whether p4c itself is c = 3 is unresolved. | numerical, broken as a c > 3 claim | adversary C3 |
| 7 | Two decoupled copies of the d = 2 c ≈ 2 four-term chain form a 10-string d = 4 bond with c = 2·c(d = 2), spectrally identical to the range-3 sublattice doubling. Inherits every assumption of the d = 2 candidate; not new evidence. Conditionally, c(b₁) + c(b₂) ≤ 3 for any two NN qubit chains if the d = 4 bound holds. | proved (identity), checked | search_clock, adversary C2 |

**Coverage (required wording).** In the sampled families (SU(2) spin-3/2; SU(2)×SU(2) spin–orbital; Z4 clock/AT; XXZ
ladders; U(1)³ anisotropic SU(4); JW free fermions) and a small random/optimizer sample (≈ 50 evaluations), no point
gave a size-converged c estimate above the SU(4)_1 calibration at the same sizes and boundary conditions. Readings above
3 (ring c_half 3.25 at p4c; Casimir and single-ring artefacts) did not survive a change of boundary condition or
estimator. Outside the SU(4)_1 neighbourhood the largest readings were consistent with c ≤ 2. In the 1D cuts examined,
no c increased monotonically with a parameter. This is a screen of symmetric families, not a search of generic d = 4
bonds [numerical, L ≤ 12 rings, L ≤ 32 open chains].

## Practical lessons for d = 4 c-scoring

* Best velocity-free ring estimator at L ≤ 12: c_half = 3[S₁₂(6) − S₈(4)]/ln 1.5 (≈ +0.05 at SU(4), +0.01 at
  Takhtajan–Babujian). Casimir c is badly fooled by slow modes, quadratic dispersions, multiplets and L ≢ 0 mod 4 for
  SU(4)-type bonds; single-ring entanglement fits read ≈ +16% high at c = 3, L = 8.
* Confirm any ring reading with open DMRG c_mid = 6[S_{L₂}(L₂/2) − S_{L₁}(L₁/2)]/ln(L₂/L₁) against SU(4) run with
  identical settings; check total spin of the ground state for SU(2) chains.
* Generic (symmetry-free) TeNPy iDMRG is impractical at d = 4; use U(1)/Sz charges.

## Folders

* [lit/](lit/) — survey (SURVEY.md) and spin-3/2 identity checks.
* [search_su2/](search_su2/) — spin-3/2 projector sphere, spin–orbital sphere, ladders (NOTES.md, data/).
* [search_clock/](search_clock/) — free-fermion bound, Z4 clock/AT, ladders, anisotropic SU(4), random search (NOTES.md).
* [adversary/](adversary/) — independent checks of every claim (ATTACK.md).
