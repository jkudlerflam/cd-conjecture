# ladder_fd: total central charge of the leading residue ladder at finite density

Status: WIP (Claude Opus 5.5 for Sal Pace, 2026-12-11). Nothing here has had human review.

Tags: [numerical] finite computation, script and sizes named; [heuristic] not controlled.
Model: `lad.py` of [ladders_r2/effective](../../../d4_nn_unbounded_20261211/ladders_r2/effective/README.md), imported
read-only through `common.py`. Energies are in units of the leg hop t_m. N = total particle number, L = rungs,
contents are written (n_0 n_1 ... n_{m-1}) by residue; "k" is the T^m momentum index (physical momentum 2πk/L).

Points: **m = 3** literal mixing point τ = t, W = 10t, X = −2t, Vp = Vm = V with V = −2.2t (controls −2.3t, −1.8t).
**m = 4** point τ = 0.1, W = 1000, λ_like = 10, λ_un = −1 (effective README item 5). m = 5, 6 were not reached.

## Summary (provisional)

1. **Which contents win [numerical].** m = 3, V = −2.2t and −2.3t: the two-residue balanced content (0, N/2, N/2)
   is lowest at every size tried (N = 2…6, L = 18…54, ρ = N/L = 1/9, 1/6, 2/9); the three-residue contents are above
   it (M1 of the adversary extended to L = 54 and ρ = 2/9). V = −1.8t: single residue lowest. **m = 4**: at N = 4 the
   one-of-each content 1111 is lowest for L = 24…40; at N = 6 the four-residue content 1122 is lowest at L = 24, 32,
   36 (40 running) but only by 0.009–0.014 t over the three-residue 0222.
2. **m = 3: the label (residue) sector looks gapped at the mixing point, so c_total → 1 [numerical, small N].**
   Bosonic Luttinger zero modes (content-change cost Δ and twist stiffness C, calibrated on hard-core bosons where
   they return v = v_F, K = 1 exactly): for the charge mode and for the single-residue control, L·Δ and L·C are
   size independent (gapless), but for the label mode (move one particle 1 ↔ 2; opposite species twist) L·Δ_s grows
   and L·C_s halves from N = 4 to N = 6 at every density and at both V, and K_s falls (0.61 → 0.36 at ρ = 1/6,
   V = −2.2t). The k = 1 spectrum of the mixed sector has a single low linear branch (the charge phonon); the second
   branch at 2πv_s/L that a gapless label mode would need is absent. Gap per moved particle ≈ 0.38t (ρ = 1/6),
   ≈ 0.14t (ρ = 1/9).
3. **The direct c estimators sit between 1 and 2 at these sizes and are not decisive.** Two-size Casimir at
   ρ = 1/6 (L = 24, 36): Σc·v = 5.18 for the mixed sector against v_c = 2.7 (charge velocity, two estimates), i.e.
   1.9 if read as one mode; single residue: 3.20 against v = 3.2–3.4, i.e. 0.95. Half-ring entanglement growth
   (L = 24 → 36 at ρ = 1/6): c = 1.37 mixed, 1.01 single residue. These include the crossover of a label gap that
   is not small compared with the finite-size charge scale (0.38t vs 2πv_c/L ≈ 0.47t at L = 36).
4. **Density window.** At ρ = 2/9 and 1/3 the charge compressibility of the mixed sector is negative (Δ_c < 0) and
   the ground levels become nearly k independent: the two-residue mixture clusters at higher density. The mixed
   liquid exists only at low density (ρ ≲ 1/6 tested).
5. **m = 4**: the label exchange scale is tiny (τ = 0.1): the 1111 ground multiplet at N = 4 has width
   0.003t (L = 24) to 0.033t (L = 40), against a charge level spacing 0.18–0.41t. ED at N ≤ 6 cannot see whether
   the four labels form a gapless liquid; a Casimir c would read ≈ 1 + 3 v_label/v_charge ≈ 1. So **these data
   cannot say whether total c grows from m = 3 to m = 4.** What they do say: m = 3 gives at most 2 mixing residues,
   and its label sector is gapped at the sizes accessible, while at m = 4 all four residues are present in the
   lowest content at N = 4 and (narrowly) N = 6.

(details, tables and caveats below; being filled in)
