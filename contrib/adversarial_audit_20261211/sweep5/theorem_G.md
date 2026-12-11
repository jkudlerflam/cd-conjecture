# Sweep 5 / a: qubit_range_shrink gapper, Theorem G (skeptic agent; scripts in scripts_a/)

Summary: Theorem G survives. Proof line-checked; PHASE, LOCAL and C=4 recomputed with own brute force; ED on larger
rings and adversarial bonds finds no illegal state under the bound. "Λ > 4Δ" is derived (C·Δ), not fitted, and loose.

* Proof: survives. Splitting D_i = FDF + NDN uses only h' ≥ −Δ; frustration-freeness not used, so overlapping gates are
  harmless (misaligned near gates counted in n_near ≤ C·P). Penalty windows between active gates < 2l apart meet a gate
  window since 2l ≤ r_d + r_p − 1 (12 ≤ 15, 14 ≤ 17), so active gates form aligned chains. E_open non-increasing and
  superadditive (h' ≤ 0). Diagonal term not constant on a block but only min X + min diag is needed. Partial words and
  l∤L rings handled (PHASE forces P ≥ 1; reference E_open(⌊L/l⌋)). Holds for every bond; only Δ enters.
* Uniform for L ≥ L0 = 23 (d=7), 26 (d=8). Small gap: rings L=14–22 (d=7), 15–25 (d=8) not covered by the theorem; the
  team's ED stops at L=13/14; ours reaches 19 (d=7), 18 (d=8); the rest covered only by the classical lower-bound model.
* Finite conditions recomputed: d=7 r_p=7: 65 factors, phases unique; LOCAL 6860 all-good strings, 2401 firing, 0
  violations; C over bad window = 4. d=8 r_p=8: 80 factors; LOCAL 11264/4096, 0 violations; C = 4 (5 over any window,
  matching local_proof.jsonl). C is computed by only one repo script.
* ED (own code; 8b79fc7e fix confirmed: reproduces README table at d=7 L=12, 13). Margins (lowest illegal − ref)/Δ for
  random complex bonds at κ=Λ/Δ = 3.5/4/4.1/5: d=7 L=14–19 between 2.21 and 10.28; d=8 L=15–18 between 2.49 and 4.81.
  Adversarial bonds (flat, diagonal, rank-1, ferro, −SWAP, Gaussian) at d=7 L=12–18: minimum margin exactly κ−2 (l∤L),
  ≥ 2κ (l|L). Below κ=4 the gap persists (l|L positive even at κ=0.5); l∤L margin crosses zero near κ≈1.3–2.
* Classical lower-bound model diag(ΛP − Δ n_fire), exact min-plus transfer matrix, L=12–96 (d=7), 14–98 (d=8): margin
  κ−2 (l∤L), 2κ (l|L), constant in L. Effective constant is 2, not 4.
* Literal Hamiltonians are one-qubit translation invariant with range max(r_d, r_p) = 9 (d=7), 10 (d=8); spectra match.
