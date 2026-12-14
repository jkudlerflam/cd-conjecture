# m = 4 mobile-label word model with the K8 three-body term: central charge on Typhon

Claude Opus 5.5 (numerics agent) for Sal Pace, 2026-12-11. Status (updated 2026-12-14): all production runs finished (v1 L = 48, v2 L = 64–128, all COMPLETED 0:0). **No c is assigned at any J; see Results.** Adversarially reviewed 2026-12-14 ([adversary/README.md](adversary/README.md)): core verdict stands; J = 1.0 L = 48 ground sector corrected, bounds and wording weakened as marked. No human review. Tags: [numerical] = computed by the
code here; [heuristic] = interpretation.

## Why this exists

Earlier large-size numerics of the q=1 (m = 4) label chain used word models that conserve all four residue counts.
The K8 route, which is the only known range-8 source of the 0↔2 swap J2, also generates at ε⁶ a residue-changing
three-body term ([mscale/MSCALE.md §1](../qubit_midrange_labels_20261211/mscale/MSCALE.md), audit ledger
[rows 75 and 78](../adversarial_audit_20261211/README.md)):

    {x, x+4, x+10} ↔ {x−1, x+5, x+9},   amplitude −0.125 = (2/3)·J2 (hierarchy: J2 = −3/16, K3 = −1/8),

residues (a, a, a+2) → (a+3, a+1, a+1), span 12. The scoring-thread DMRG
([midrange_scoring/dmrg](../d4_starting_points_search_20261211/midrange_scoring/dmrg/NOTES.md)) and the
`largesize` DMRG both omitted it, and the scoring thread's L = 128 run was unconverged. This folder runs the model
with the term, on open chains at L = 48–128, with χ ladders and explicit convergence filters, to decide whether the
entanglement profile gives a converged c.

## Results (final data, analysed 2026-12-14)

**Short answer.** The convergence filter passes at L = 48 and 64 only, for every setting. L = 96 and 128 are not
converged at χ = 1024: max|ΔS| is 0.04–0.18 and the truncation error is 2e−5 to 8e−5. Every L ≥ 96 stage also
ran to the sweep cap. That leaves two converged sizes per setting, and the rule needs three, so **c is undecided at
J = 0.25, 0.5 and 1.0 with c3 = 2/3, and in the c3 = 0 control** [numerical]. None of the data supports
c ≈ 1 or c ≈ 2. The heuristic estimates below, from unconverged L = 128, give slopes 6 ΔS/Δln L between L = 64
and 128 of ≈ 3.2–3.5 (J = 0.25), 3.6–4.2 (J = 0.5) and 3.7–4.5 (J = 1.0), depending on which bond or bond
average is used; they are lower bounds only if the L = 128 entropy keeps rising with further optimisation, which
is an empirical trend, not a guarantee. On that assumption they argue against c ≈ 1 and c ≈ 2 as the explanation
of the entropy growth at these sizes. The value 4 is reached only with the midpoint (dip) bond, which is biased
upward; the peak-bond and central-half-mean estimators give 3.6–3.9 at J = 0.5 and 1.0 (corrected after
adversary). As the scoring thread warned, this reads as label-counting entropy at
pre-asymptotic sizes, not as a measurement of c [heuristic].

**Data used.** L = 48 comes from v1 for all four settings, and J = 1.0 L = 64 also comes from v1. Everything else comes
from v2. Where a v1 partial file and a v2 file cover the same (J, c3, L), the v2 file is kept, because it reaches
χ = 1024. The v1 and v2 stages agree to all printed digits wherever both exist. Analysis:
`python3 analyze_c.py --profiles runs/typhon/m4labels-{J,c}*/results` (pure Python, a few seconds), output in
[`analysis_final.txt`](analysis_final.txt).

| run | Slurm | state, elapsed | sizes used here |
|---|---|---|---|
| m4labels-J0.25_L48-64-20261211T152223Z | 17964105 | cancelled by hand (memory; see v1 table) | J 0.25 L48 (Z 0, 2; χ 1536) |
| m4labels-J0.5_L48-64-20261211T152223Z | 17964108 | cancelled by hand | J 0.5 L48 (Z 0, 2; χ 1536) |
| m4labels-J1.0_L48-128-20261211T152223Z | 17964111 | cancelled by hand | J 1.0 L48 (Z 0; χ 1536), L64 (Z 0; χ 1024) |
| m4labels-ctrl_c3_0_J0.25_L48-96-20261211T152223Z | 17964112 | cancelled by hand | c3 = 0 L48 (Z 0; χ 1536) |
| m4labels-J0.25_L64-v2-20261211T170417Z | 17964406 | COMPLETED 0:0, 2:59 h | J 0.25 L64 (Z 0, 2) |
| m4labels-J0.5_L64-v2-20261211T170417Z | 17964407 | COMPLETED 0:0, 2:48 h | J 0.5 L64 (Z 0, 2) |
| m4labels-J0.25_L96-v2-20261211T170417Z | 17964408 | COMPLETED 0:0, 8:13 h | J 0.25 L96 (Z 0) |
| m4labels-J0.5_L96-v2-20261211T170417Z | 17964409 | COMPLETED 0:0, 7:20 h | J 0.5 L96 (Z 0) |
| m4labels-J0.25_L128-v2-20261211T170417Z | 17964410 | COMPLETED 0:0, 15:36 h | J 0.25 L128 (Z 0) |
| m4labels-J0.5_L128-v2-20261211T170417Z | 17964411 | COMPLETED 0:0, 12:31 h | J 0.5 L128 (Z 0) |
| m4labels-J1.0_L96-128-v2-20261211T170417Z | 17964412 | COMPLETED 0:0, 17:05 h | J 1.0 L96, L128 (Z 0) |
| m4labels-ctrl_c3_0_J0.25_L64-96-v2-20261211T170417Z | 17964413 | COMPLETED 0:0, 9:25 h | c3 = 0 L64, L96 (Z 0) |

Every v2 log ends each size with `L=<L> exit=0`. Each v2 job reached the last χ (1024) for every size, and no
budget stop fired.

### Energies, convergence, entanglement [numerical]

Values are at the last χ in each sector. ΔE and max|ΔS| are taken against the previous χ. "terr" is the last stage's
truncation error. S_mid is the entropy at the L/2 bond. cCC is the Calabrese–Cardy fit, and its "all" and "central"
windows coincide at L ≤ 64. ⟨n_a⟩ is the mean occupation of residue a = 0..3. "conv" is the README filter. ◀ marks
the ground sector where both sectors were run.

**J = J2 = 0.25, c3 = 2/3**

| L | Z | χ | E | ΔE | max\|ΔS\| | terr | S_mid | cCC all / cen | conv | ⟨n_a⟩ |
|---|---|---|---|---|---|---|---|---|---|---|
| 48 | 0 | 1536 | −0.4527790612 | −3e−11 | 6e−6 | 7e−24 | 2.5710 | 5.48 | yes | 1.11 1.89 1.89 1.11 |
| 48 | 2 ◀ | 1536 | −0.4562367733 | −2e−13 | 6e−8 | 8e−25 | 2.7933 | 8.44 | yes | 1.89 1.11 1.89 1.10 |
| 64 | 0 ◀ | 1024 | −0.9535479405 | −5.5e−5 | 1.6e−3 | 5.4e−7 | 2.8803 | 4.74 | yes | 2.00 ×4 |
| 64 | 2 | 1024 | −0.9323401866 | −6.6e−5 | 2.5e−3 | 7.0e−7 | 2.8933 | 7.01 | yes | 2.12 1.83 2.22 1.84 |
| 96 | 0 | 1024 | −1.8628638317 | −1.2e−3 | 5.1e−2 | 2.7e−5 | 3.2778 | 5.82 / 3.27 | NO | 3.00 ×4 |
| 128 | 0 | 1024 | −2.7347306683 | −2.9e−3 | 1.5e−1 | 4.7e−5 | 3.2813 | 5.79 / 3.67 | NO | 4.00 ×4 |

**J = J2 = 0.5, c3 = 2/3**

| L | Z | χ | E | ΔE | max\|ΔS\| | terr | S_mid | cCC all / cen | conv | ⟨n_a⟩ |
|---|---|---|---|---|---|---|---|---|---|---|
| 48 | 0 | 1536 | −1.6253858437 | −2e−11 | 6e−6 | 4e−24 | 2.5752 | 5.11 | yes | 1.36 1.64 1.64 1.36 |
| 48 | 2 ◀ | 1536 | −1.6307460790 | −9e−13 | 3e−8 | 1e−24 | 2.7982 | 6.90 | yes | 1.93 1.07 1.93 1.07 |
| 64 | 0 ◀ | 1024 | −2.5788481904 | −1.1e−4 | 2.5e−3 | 8.4e−7 | 2.8138 | 2.44 | yes | 2.00 ×4 |
| 64 | 2 | 1024 | −2.5253571245 | −1.4e−4 | 3.6e−3 | 1.2e−6 | 2.8639 | 5.65 | yes | 2.23 1.74 2.27 1.77 |
| 96 | 0 | 1024 | −4.3453452229 | −2.3e−3 | 5.3e−2 | 3.2e−5 | 3.2774 | 4.66 / 2.58 | NO | 3.00 ×4 |
| 128 | 0 | 1024 | −6.0751078426 | −5.7e−3 | 1.5e−1 | 6.3e−5 | 3.3038 | 5.20 / 3.94 | NO | 4.00 ×4 |

**J = J2 = 1.0, c3 = 2/3** (only Z = 0 was run, at every size)

| L | Z | χ | E | ΔE | max\|ΔS\| | terr | S_mid | cCC all / cen | conv | ⟨n_a⟩ |
|---|---|---|---|---|---|---|---|---|---|---|
| 48 | 0 | 1536 | −4.0983026502 | −9e−11 | 3e−6 | 5e−24 | 2.5682 | 4.73 | yes | 1.52 1.48 1.48 1.52 |
| 64 | 0 | 1024 | −5.9776478645 | −2.6e−4 | 3.7e−3 | 1.5e−6 | 2.8158 | 1.54 | yes | 2.00 ×4 |
| 96 | 0 | 1024 | −9.5235640063 | −4.5e−3 | 6.4e−2 | 4.3e−5 | 3.3027 | 4.02 / 2.44 | NO | 3.00 ×4 |
| 128 | 0 | 1024 | −13.0337297996 | −1.1e−2 | 1.8e−1 | 7.6e−5 | 3.3337 | 4.77 / 3.94 | NO | 4.00 ×4 |

**Control J = J2 = 0.25, c3 = 0** (only Z = 0 was run, at every size)

| L | Z | χ | E | ΔE | max\|ΔS\| | terr | S_mid | cCC all / cen | conv | ⟨n_a⟩ |
|---|---|---|---|---|---|---|---|---|---|---|
| 48 | 0 | 1536 | −0.4495010628 | −2e−10 | 3e−8 | 2e−23 | 2.5259 | 4.10 | yes | 1 2 2 1 (pure 1221) |
| 64 | 0 | 1024 | −0.9482369601 | −2.1e−5 | 7.3e−4 | 1.0e−7 | 2.7950 | 3.59 | yes | 2.00 ×4 |
| 96 | 0 | 1024 | −1.8520650314 | −1.0e−3 | 4.0e−2 | 1.9e−5 | 3.2575 | 5.15 / 2.74 | NO | 3.00 ×4 |

The control's L = 64 energy (−0.948237 at χ = 1024) sits 8e−5 below the scoring thread's 2222 value (−0.94816 at
χ = 384), as a variational improvement should, so the two codes agree. At L = 96 and 128 the energy still dropped by
1e−3 to 1e−2 from χ = 512 to 1024, and S_mid rose by 0.04–0.06 (L = 96) and 0.15–0.18 (L = 128). Every stage at
L ≥ 96 ran the full 13 sweeps without reaching ΔE < 1e−8. All L ≥ 64 ladders increase S_mid monotonically with χ.
The L = 48 ladders do not: at J = 0.5 and 1.0 (Z = 0) the χ = 128 stage, which hit the sweep cap with an
unrelaxed composition, has S_mid 0.007 and 0.049 above the converged value (corrected after adversary).

### c estimators and verdict [numerical]

| setting | converged sizes (ground Z) | cCC at the converged sizes | c_mid 48→64, ground sector | c_mid 48→64, Z = 0 at both | S_mid slope (≥ 3 sizes) | verdict |
|---|---|---|---|---|---|---|
| J 0.25, c3 2/3 | 48 (Z 2), 64 (Z 0) | 8.44, 4.74 | 1.81 | 6.45 | — | undecided |
| J 0.5, c3 2/3 | 48 (Z 2), 64 (Z 0) | 6.90, 2.44 | 0.33 | 4.98 | — | undecided |
| J 1.0, c3 2/3 | 48 (Z 2, ED†), 64 (Z 0*) | — (Z 2 not run in DMRG; Z 0: 4.73), 1.54 | 0.42† | 5.16 | — | undecided |
| J 0.25, c3 0 | 48 (Z 0*), 64 (Z 0*) | 4.10, 3.59 | 5.61 | 5.61 | — | undecided |

\* only Z = 0 was computed in DMRG, so the ground sector is not checked there.
† Corrected after adversary: ED at L = 48 (adversary run m4labels-adv-ed-20261214T203903Z, Slurm 18057799) puts
the J = 1.0 ground state in Z = ±2 (E = −4.1064461, 2121 at 96.5 %), 0.0081 below the Z = 0 state used above
(ED reproduces that Z = 0 energy, −4.0983026502, to all digits). Exact ED S_mid(L = 48, Z = 2) = 2.7958, so the
ground-sector c_mid 48→64 at J = 1.0 is 0.42, not 5.16. The c3 = 0 control's L = 48 ground sector is Z = 0 (1221),
confirmed by the same ED at J = 0.25 (Z = 2 is 0.0027 higher).

The rule fails at every J. First, there are only two converged sizes. Second, the estimators disagree by factors of
1.6–21 even on those two sizes (up to 12 at J = 1.0 with the ED ground sector; corrected after adversary). The
CC "fits" at L ≤ 64 have little independent content: at L = 48 the window holds bonds 16, 24, 32, i.e. two distinct
values by reflection, and at L = 64 three, so the fit is set by the midpoint dip (corrected after adversary). Third, the CC fit drifts by 12–67 % between L = 48 and 64. The midpoint pair from 48 to 64
depends mainly on which sector is used at L = 48 (1.81 against 6.45 at J = 0.25), so it measures the sector change,
not c.

**Heuristic bounds from the unconverged sizes** [heuristic]. These are not used for the verdict. S_mid increased
monotonically with χ along every L ≥ 64 ladder. Assume it keeps increasing above χ = 1024. Then the χ = 1024
S_mid at L = 96 and 128 is a lower bound. (Corrected after adversary: this is not guaranteed. Monotonicity failed
in the converged L = 48 ladders (χ = 128 overshoot up to 0.049), and at L = 128 the χ = 512 → 1024 change in S
(0.15) is far larger than any discarded-weight effect at truncation error 5e−5, so the χ = 1024 states are
under-optimised at the sweep cap, not merely truncated; the direction of further change is an empirical trend.) Paired with the converged L = 64 value, it bounds 6 ΔS_mid / Δln L from
below:

| setting | 64→96 (midpoint) | 64→96 (3-bond smoothed) | 64→128 (midpoint) | 64→128 (3-bond smoothed) |
|---|---|---|---|---|
| J 0.25, c3 2/3 | ≥ 5.88 | ≥ 4.80 | ≥ 3.47 | ≥ 3.36 |
| J 0.5, c3 2/3 | ≥ 6.86 | ≥ 5.23 | ≥ 4.24 | ≥ 3.97 |
| J 1.0, c3 2/3 | ≥ 7.20 | ≥ 5.41 | ≥ 4.48 | ≥ 4.17 |
| J 0.25, c3 0 | ≥ 6.84 | ≥ 5.34 | — (no L128) | — |

The profiles are not smooth on the block bonds. The midpoint bond is a local **dip** at L = 64 (depth 0.06–0.13 below
its neighbours) and at L = 128 (0.03–0.06), and a **peak** at L = 96. So an oscillation longer than one block survives
the "one Friedel phase" sampling, and any pair that mixes L = 96 with L = 64 or 128 is biased upward. The 64→128 pair
compares the same phase and is the cleaner number. The "3-bond smoothed" columns use (S[m−1] + 2S[m] + S[m+1])/4
around the midpoint bond m and only partly remove the oscillation (by reflection symmetry it equals the mean of the
midpoint and its neighbour). Even so, the 64→128 slope is ≈ 3.4–4.5 with these two estimators and rises with J.
Corrected after adversary: other same-phase estimators give 3.24 / 3.69 / 3.87 (largest bond) and 3.39 / 3.58 / 3.66
(mean over the central half, with the matching mean of ln chord) at J = 0.25 / 0.5 / 1.0
([adversary/bounds.txt](adversary/bounds.txt)), so the slope is ≈ 3.2–4.5, and ≥ 4 only for the dip-biased
midpoint and smoothed columns at J = 0.5, 1.0. On the monotonicity assumption it is not compatible with c ≈ 1 or
c ≈ 2 setting the entropy growth on these sizes. This is the scoring thread's caveat in action: entropy grows faster
than a c ≤ 4 CFT would allow at L ≤ 128, so the entanglement does not measure c here.

### Ground sector [numerical, heuristic where marked]

* At L = 48 (N = 6) the K3 ground state is in Z = ±2 for J = 0.25 and 0.5. The margins are 0.0035 and 0.0054,
  far above ΔE, so the sector is resolved. Its composition is mostly 2121/1212-like: ⟨n_a⟩ ≈ (1.9, 1.1, 1.9, 1.1).
  This matches the ED at J = 0.1.
* At L = 64 (N = 8) the order reverses. Z = 0 is below Z = 2 by 0.0212 (J = 0.25) and 0.0535 (J = 0.5), and it has
  balanced ⟨n_a⟩ = 2.00 for each residue. Both sectors are converged and the gap is resolved.
* Explanation [heuristic]: K3 changes n_even − n_odd by ±6, so Z = (n_even − n_odd) mod 6 and N fix which
  compositions a sector can reach. For N ≡ 2 mod 4 (L = 48) no balanced composition exists, and 2121-type (Z = 2)
  beats 1221-type (Z = 0). For N ≡ 0 mod 4 (L = 64, 96, 128) the balanced composition lies in Z = 0, and Z = 0 wins
  at L = 64 by margins about 400–500 times ΔE (corrected after adversary). ED (adversary run
  m4labels-adv-ed-20261214T203903Z, Slurm 18057799) agrees at every even N it reaches, for J = 0.25, 0.5 and 1.0:
  N = 4 (L = 32): Z = 0 (1111) by 0.06–0.22; N = 6 (L = 48): Z = ±2 (2121) by 0.0035 / 0.0054 / 0.0081. At N = 2
  (L = 16), where K3 cannot act, Z = 0 and Z = 2 are exactly degenerate. Without K3, N = 6 has Z = 0 lowest at all
  three J, so the Z = 2 ground state at N ≡ 2 mod 4 is a K3 effect, not forced by N alone.
* **Not checked:** L = 96 and 128 ran only Z = 0. They are in the same N ≡ 0 mod 4 class as L = 64, so Z = 0 is the
  expected ground sector [heuristic], but this was not computed. At J = 1.0 (all sizes) and in the c3 = 0 control
  (all sizes) only Z = 0 was run, so the ground sector is unchecked there too. For c3 = 0, ED at J = 0.1 and L = 48
  had Z = 0 (1221) lowest. Corrected after adversary: ED now settles L = 48 for both. At J = 1.0 the ground state
  is Z = ±2 (2121), 0.0081 below the Z = 0 state the DMRG used, so the J = 1.0 L = 48 entries are not ground-sector
  values. In the c3 = 0 control at J = 0.25 the ground state is Z = 0 (1221), 0.0027 below Z = 2. J = 1.0 L = 64
  remains unchecked.
* **Consequence.** L = 48 is in a different commensurability class from L = 64–128. Any size series that starts at
  L = 48 mixes classes, so the c_mid(48→64) values above are not c estimates. A usable series needs N ≡ 0 mod 4
  sizes only: L = 32, 64, 96, 128, 160, … Of these, only L = 32 (ED) and L = 64 are converged (L = 32 added after
  adversary). The J = 1.0 c_mid(48→64) also crosses sectors: its L = 48 ground state is Z = ±2 (ED).

### Which residues take part [numerical]

At L ≥ 64 the Z = 0 states have ⟨n_a⟩ = N/4 for every residue, to 10⁻³, with and without K3. With K3 the deviations
from N/4 are 1e−3 at J = 0.25 and below 5e−4 at J = 0.5 and 1.0. The control conserves every residue count, so it
is the balanced composition 2222 (L = 64) and 3333 (L = 96). Only the means ⟨n_a⟩ are recorded, not the composition
weights. So the data show that all four residues are equally occupied at L ≥ 64. They do not show how many label
modes are gapless. The two-residue (c = 2) pairing scenario would need an unbalanced ⟨n_a⟩, and no ground state at
L ≥ 64 has one.

Corrected after adversary. Reflection maps residue a to 3 − a on L ≡ 0 mod 4, so ⟨n_0⟩ = ⟨n_3⟩ and ⟨n_1⟩ = ⟨n_2⟩
are forced for a non-degenerate state; only ⟨n_0⟩ = ⟨n_1⟩ is a finding, and balanced means alone would also fit an
equal superposition of two-residue compositions (e.g. 4400 + 0044, both in Z = 0). The adversary computed the
exact distributions P(n_a) of the final χ = 1024 MPS from the checkpoints (run m4labels-adv-compdist-20261214T203958Z,
Slurm 18057800; [adversary/README.md](adversary/README.md)). The control states are single compositions (2222 at
L = 64, 3333 at L = 96; Var n_a < 1e−10). With K3, Z = 0, the balanced composition carries 97–98 % (L = 64),
90–97 % (L = 96) and 80–93 % (L = 128) of P(n_a), with narrow unimodal tails (Var n_a 0.04–0.40, rising with L and
falling with J). No state is a superposition of two-residue compositions, so the means statement holds as
stated, and the pairing scenario is excluded for these states (still only Z = 0 at L ≥ 96). The L = 48 states are imbalanced (2121-like in Z = 2, 1221-like in Z = 0, mixed 1.52/1.48 at J = 1.0)
because N = 6 forces it.

### Effect of the three-body term (J = 0.25, Z = 0, c3 = 2/3 against c3 = 0) [numerical]

| L | E (c3 2/3) | E (c3 0) | difference | S_mid (2/3 / 0) | cCC (2/3 / 0) |
|---|---|---|---|---|---|
| 48 | −0.452779 (Z 0; Z 2: −0.456237) | −0.449501 | −0.0033 (Z 2: −0.0067) | 2.571 / 2.526 | 5.48 / 4.10 |
| 64 | −0.953548 | −0.948237 | −0.0053 | 2.880 / 2.795 | 4.74 / 3.59 |
| 96 (unconverged) | −1.862864 | −1.852065 | −0.0108 | 3.278 / 3.258 | 5.82 / 5.15 (all) |

K3 lowers the Z = 0 energy by an amount that grows with L, roughly 0.0033 → 0.0053 → 0.011, or 5.5e−4 to 9e−4 per (corrected after adversary; the L = 96 value compares two unconverged energies, each still
moving by ~1e−3 per χ doubling)
particle. It raises S_mid by 0.05–0.09 at the converged sizes and raises the CC fit by about 1.1–1.4. At L = 48 it
moves the ground state into Z = ±2. It does not make L = 96 converge: ΔS is 0.051 with K3 against 0.040 without, and
the truncation error is 2.7e−5 against 1.9e−5. Both variants share the same failure (no converged third size, and
entropy growth above 4 per ln L between 64 and 96), so omitting K3 was not what blocked a c in the earlier DMRG
[numerical for the two sizes compared, heuristic as a general statement].

### Against earlier claims

* **Audit row 75** (the K8 three-body ε⁶ term exists and the word models omit it): this folder includes the term. At
  the sizes reached, including it changes energies by 5.5e−4 to 9e−4 per particle (corrected after adversary) and changes the L = 48 ground sector.
  It does not change the convergence picture or the absence of a c. Row 75 still holds as stated: the term matters
  for which composition and sector wins, as at L = 48. Our data do not suggest it changes the infrared conclusion,
  which stays undecided.
* **Audit row 78** (the scoring DMRG omits K8; c_mid 11–12 > m printed from unconverged S): confirmed and extended.
  With converged L = 48 and 64, and with K3, the c_mid values are still not central charges, and they depend on the
  sector by factors of 3.6–15. The row 78 point that 1221 lies below the balanced reference at L = 48 has a K3
  counterpart: with K3, Z = ±2 (2121/1212) is lowest at L = 48. With N ≡ 0 mod 4 the balanced state wins again
  (L = 64).
* **qubit_midrange_labels items 16–17** ("no c can be assigned"; the L = 128 all-residue state is unconverged): still
  true, now with K3 and χ = 1024. The L = 128 entropy moves by 0.15–0.18 per χ doubling at χ = 1024. The item 9
  candidates (c = 2 paired liquid at J ≈ 3–4t, or c ≤ 1 locked at J ≳ 6t) concern J2 ≈ 0 and larger J. They were
  not tested here: J ≤ 1 and J2 = J throughout.
* **midrange_scoring** (q = 1, J2 = J: the balanced all-4 content wins to L = 96, and entanglement c fails): consistent.
  The balanced content gives the Z = 0 ground state at L = 64 with K3 included. The scoring thread's balanced c_mid
  32→64 was 4.0 / 1.5 / 0.6 at J = 0.25 / 0.5 / 1.0, and 5.1 for 64→96 at χ-limited sizes. Our converged CC fits at
  L = 64 fall with J in the same way (4.74 / 2.44 / 1.54); corrected after adversary: those fits track the growing
midpoint dip (0.06 / 0.12 / 0.13) on three distinct bonds, so the parallel is not evidence about c. Our 64→128 heuristic bounds rise with J (3.5 / 4.2 / 4.5 midpoint; 3.4 / 3.6 / 3.7 central-half mean), so
  a small-size estimate that falls with J is not reproduced at larger L. That supports the scoring thread's caveat
  that none of these numbers is a central charge.

### What would decide it

A third converged size in the N ≡ 0 mod 4 class. That means L = 96 at χ ≈ 2048–3072: ΔS = 0.05 at χ = 1024, and S
moved by ≈ 0.15 → 0.05 per doubling. By the memory table that needs more than a whole 384 GB node with this two-site
code, so it would need single-site DMRG with subspace expansion, or a different blocking. It also needs Z = 2 runs at
L = 96 to check the sector. Corrected after adversary: in this class L = 32 (N = 4) is also exact by ED (Z = 0,
1111), so 32, 64, 96 would formally give three sizes, but L = 32 is very small; a clean series needs L = 96 and 128.
Because the L ≥ 96 stages stopped at the sweep cap with a truncation error (2e−5 to 8e−5) too small to explain
ΔS ≈ 0.05–0.18, extra sweeps at χ = 1024 resumed from the existing checkpoints should be tried first, to separate
under-optimisation from χ truncation before any χ > 1024 run. Until then the folder's result is negative: **no c at J ≤ 1, J2 = J, with or without the
K8 three-body term** [numerical].

## Model

Open chain, L sites, N = L/8 hard-core bosons (ν = 1/8), allowed configurations P4: consecutive gaps ≥ 4.

    H = Σ_x 2t n_x + Σ_{g=4..7} V(g) n_x n_{x+g}                     V(4..7) = −2t (equal contacts)
        − t   Σ (hop by 4)                                            K_m
        − J   Σ ({0,5}→{1,8}, {0,5}→{−3,4})                            residue-1 swaps (q1_heavy_R8)
        − J2  Σ ({0,6}→{−2,4})                                         0↔2 swap (K8)
        − c3·J2 Σ ({0,4,10}→{−1,5,9})                                  NEW: K8 three-body term, c3 = 2/3
        + h.c.

Every move carries projectors (1 − n_s) on spectator sites at a forbidden distance from exactly one of the initial
and final sets, so H is block diagonal in allowed/forbidden. A penalty U = 5t on forbidden pairs lifts the forbidden
block; the allowed ground state is exact (the scoring thread checked U = 5t vs 10t to 1e−13). This is the scoring
thread's `occmodel.py` model with J2 = J plus the K3 line; the move tables, contacts, spectator rule and blocking are
imported unchanged.

* **Which model this is.** J (heavy gadget) and J2 (K8) have independent jet amplitudes, so J2 = J is a choice; K3
  then follows at (2/3)·J2. The contacts come out unequal at ε⁶ but are restored to −2t by range-6/8 diagonal jets
  (MSCALE lemma L6). With J2 = J, c3 = 2/3 this is the realised K8 route at ε⁶. Left out: the ε⁷ N-changing
  terms (0.333, present already in the NN chain) and all ε⁸ terms.
* **Sign of c3 is a gauge choice** [proved]. K3 changes n_odd by ±3 and every other term conserves n_odd, so
  (−1)^{n_odd} flips K3 alone. Spectra and entanglement do not depend on the sign. The smoke job checks this:
  energies for c3 = ±2/3 agree to 1e−9.
* **Symmetry** [proved]. K3 changes (n0, n1, n2, n3) by (−2, +2, −1, +1) at even anchors and by the opposite
  even/odd pattern at odd anchors. The only surviving abelian charges are N and Z = (n_even − n_odd) mod 6. The MPS
  uses U(1) × Z6. On L ≡ 0 mod 4, reflection maps Z → −Z, so sectors 2 and 4 are exactly degenerate; sector 0
  maps to itself. Production runs sectors 0 and 2.
* **Blocking.** MPS site = 8 physical sites (d = 19 allowed block states; MPO bond dimension 79). K3 can touch three
  consecutive blocks; two-site DMRG with the mixer reaches it. The smoke job compares against bs = 12 (d = 69, all
  moves within two blocks) and ED.
* **Start state.** K3 is the only term that mixes compositions. A single product start can lock into a decoupled
  composition block: at L = 32, Z = 0, the product start converged to E = 0.46662 in block 1012, while ED gives
  0.43211 (isolated 1111 block) [numerical]. Production therefore starts from the normalised equal superposition of
  the product states of the 8 most balanced compositions in the sector (`--start mix`). That reproduces ED in every
  sector.

## Files

| file | role |
|---|---|
| `k3model.py` | `K3BlockModel` (blocked TeNPy MPO with K3, U(1)×Z6), sector helpers, superposition start. Imports `occmodel.py`, `occblock.py`, `dmrgrun.py` from `contrib/d4_starting_points_search_20261211/midrange_scoring/dmrg/`. |
| `ed_k3.py` | Independent configuration-space ED (sector- or composition-resolved; H0 and the K3 part kept separate). It shares only the parameter table with the MPO code. |
| `m4c_dmrg.py` | Production driver. It runs the χ ladder (outer) over sectors (inner) and records, per stage, E, truncation error, sweeps, time, the full S profile, CC fits, max\|ΔS\| and ΔE against the previous χ, and ⟨n_a⟩. The JSON is rewritten after every stage. A budget stop skips a χ whose predicted time overruns the budget. `--ckpt` checkpoints after every stage and resumes from an existing checkpoint (since v2). |
| `cfit.py` | Pure-Python CC profile fit, midpoint entropy and pair estimator. |
| `analyze_c.py` | Pure Python (runs on the Mac). Takes result directories or JSON files, keeps the highest-χ copy of each (J, c3, L), picks the ground sector, applies the convergence filter, prints per-sector tables, c estimators and the README-rule verdict, and, as diagnostics only, Z = 0 pairs and heuristic lower bounds from unconverged sizes. |
| `analysis_final.txt` | Output of `analyze_c.py --profiles` on all final results (2026-12-14). |
| `smoke_ed.py`, `smoke_check.py`, `run_smoke.sh` | Smoke job. |
| `run_ladder.sh` | Production wrapper: one J and c3, several sizes in sequence, each with its own wall-clock budget; passes `--ckpt ~/cd-conjecture/ckpt/m4labels_20261211/<TAG>_L<L>.pkl` (since v2). |
| `resume_test/` | Kill-and-resume tests of the checkpointing (`run_m4_resume_test.sh` modes inproc, part1, part2, `compare_m4.py`) and the frozen pre-checkpoint driver `m4c_dmrg_nockpt_ref.py` they compare against. |
| `jobs/*.job.json` | Typhon recipes. Every local import is listed. |

## Smoke job (`jobs/smoke.job.json`)

Run **m4labels-smoke-20261211T150237Z**, Slurm **17964024**, typhon-node6, 8 CPUs, COMPLETED 0:0 in 19 min.
`smoke_check.py`: **ALL OK** (results in `runs/typhon/m4labels-smoke-20261211T150237Z/results/`). An earlier
submission (m4labels-smoke-20261211T145707Z, Slurm 17963991) was cancelled by hand. It was too slow, and its single
product start locked into the wrong block at L = 32, Z = 0, which is why the superposition start exists.

| check | got | known | source of known value |
|---|---|---|---|
| ED, L=32, N=4, composition 1111, J=J2=0.1, no K3 | 0.4321130326 | 0.43211303 | scoring NOTES validation table |
| ED, L=48, N=6, all compositions, J=J2=0.1, no K3 (min over Z) | 0.1903695029 (Z=0, 100 % 1221) | 0.190370 (100 % 1221) | audit sweep 10 (own ED, dim 1,107,568) |
| ED, same, with K3 c3 = +2/3 (min over Z) | 0.1884028444 (Z=±2; 2121 / 1212 at 83.5 %) | 0.188403 (2121 49 % / 1212 34 % in a mixed eigsh vector) | audit sweep 10 |
| ED gauge check c3 = +2/3 vs −2/3, Z = 0, 2, 4 | equal to ≤ 2e−15 | — | gauge argument above |
| ED mirror check Z=2 vs Z=4 | equal to 2e−15 | — | reflection |
| DMRG bs=8, L=32, Z=0/2/4, χ=128, vs own ED | 0.4321130326 / 0.4512008356 / 0.4512008356, deviation ≤ 2e−14 | ED | `ed_k3.py` |
| DMRG bs=8, L=48, Z=2 / Z=0, χ=256 (truncation error 3e−6 / 1e−6) | 0.18840664 / 0.18922034 | ED 0.18840284 / 0.18921237 | deviation 4e−6 / 8e−6 (χ-limited) |
| DMRG bs=12, L=48, Z=2, χ=128 | 0.18840648 | ED 0.18840284 | consistent with bs=8 |
| L=32, Z=0, single product start (diagnostic) | 0.46662 | ED 0.43211 | shows the lock-in; superposition start required |

The audit's dimension (1,107,568) matches the sum of the three Z sectors (367,864 + 2 × 369,852). With the
K3 term the L=48 ground state moves from Z=0 (1221) to the degenerate Z=±2 pair (2121 / 1212). Z=0 is lowered too,
to 0.18921, and is still 96 % 1221.

**Timing (8 CPUs, 6 threads, bs = 8, MPO χ = 79):**
* L=48: 9 sweeps took 46 s at χ=128 and 97–128 s at χ=256.
* L=64, J=0.25: 7 sweeps took 108 s at χ=128 and 312 s at χ=256.
* At L=64 and χ=256 in Z=0 the energy is −0.95276, already below the no-K3 scoring-thread 2222 value
  (−0.94816 at χ=384).

The production scripts gained `--max-sweeps`, `--E-tol` and `--mixer-off-after` options after the smoke job;
the defaults reproduce the smoke settings. `run_ladder.sh` uses 12 sweeps, 1e−8 and 6.

## Production ladder

Settings common to every production job: 8 CPUs, OMP/MKL threads = 8 (checked in each log), J2 = J, bs = 8.
Results go to `runs/typhon/<run>/results/<tag>_L<L>.json`, plus `<tag>_analysis.txt` from `analyze_c.py` at the end.

### v2 runs (submitted 2026-12-11 17:04 UTC; all COMPLETED 0:0, elapsed 2:48–17:05 h, see Results for per-job elapsed)

These use the checkpointing driver (see "Checkpoint and resume" below) and the χ ladder 128 → 1024 (χ = 1536 dropped
at L ≥ 64, see "Memory"). Sizes that v1 finished are not rerun.

| run (suffix -v2-20261211T170417Z) | Slurm | J | c3 | Z | sizes : budget (h) | mem | time / QoS | projected wall | projected end (UTC) |
|---|---|---|---|---|---|---|---|---|---|
| m4labels-J0.25_L64 | 17964406 | 0.25 | 2/3 | 0, 2 | 64:7 | 150G | 08:00:00 short | ~3.5 h | Dec 11 ~20:30 |
| m4labels-J0.5_L64 | 17964407 | 0.5 | 2/3 | 0, 2 | 64:7 | 150G | 08:00:00 short | ~3.5 h | Dec 11 ~20:30 |
| m4labels-J0.25_L96 | 17964408 | 0.25 | 2/3 | 0 | 96:13 | 180G | 14:00:00 short | 5–7 h | Dec 11 22:00 – Dec 12 00:00 |
| m4labels-J0.5_L96 | 17964409 | 0.5 | 2/3 | 0 | 96:13 | 180G | 14:00:00 short | 5–7 h | Dec 11 22:00 – Dec 12 00:00 |
| m4labels-J0.25_L128 | 17964410 | 0.25 | 2/3 | 0 | 128:29 | 180G | 1-08:00:00 medium | 11–14 h | Dec 12 04:00–07:00 |
| m4labels-J0.5_L128 | 17964411 | 0.5 | 2/3 | 0 | 128:29 | 180G | 1-08:00:00 medium | 11–14 h | Dec 12 04:00–07:00 |
| m4labels-J1.0_L96-128 | 17964412 | 1.0 | 2/3 | 0 | 96:13, 128:29 | 180G | 1-20:00:00 medium | 17–21 h | Dec 12 10:00–14:00 |
| m4labels-ctrl_c3_0_J0.25_L64-96 | 17964413 | 0.25 | 0 (control) | 0 | 64:6, 96:13 | 180G | 20:00:00 short | 6.5–8.5 h | Dec 12 ~00:00–01:30 |

Recipes: `jobs/v2_*.job.json`. Time limits are about 2.3–2.7× the projected wall time; the per-size budgets are set
so that the budget stop's deliberately pessimistic χ³ prediction (8× the χ = 512 stage) still admits χ = 1024.

### Superseded runs (v1, submitted 2026-12-11 15:22 UTC, cancelled 17:04 UTC)

v1 ran `run_ladder.sh` without checkpoints, χ ladder 128 → 1536, 3-00:00:00 on QoS medium. All eight were cancelled
by hand (scancel) after a final `fetch`, because at χ = 1024 every remaining size needs more memory than the job had
(see "Memory"). The finished stages are kept in `runs/typhon/<run>/results/` and are final for the sizes marked done.

| run (suffix -20261211T152223Z) | Slurm | mem | MaxRSS at cancel | state at cancel | kept |
|---|---|---|---|---|---|
| m4labels-J0.25_L48-64 | 17964105 | 48G | 44.8 GiB | L48 done to χ 1536; L64 χ 512 Z=0 done, Z=2 running | **L48 final**; L64 partial (rerun in v2) |
| m4labels-J0.25_L96 | 17964106 | 64G | 23.1 GiB | L96 χ 256 done, χ 512 running | partial (rerun) |
| m4labels-J0.25_L128 | 17964107 | 80G | 23.3 GiB | L128 χ 256 done, χ 512 running | partial (rerun) |
| m4labels-J0.5_L48-64 | 17964108 | 48G | 45.3 GiB | L48 done to χ 1536; L64 χ 512 Z=0 done, Z=2 running | **L48 final**; L64 partial (rerun) |
| m4labels-J0.5_L96 | 17964109 | 64G | 45.0 GiB | L96 χ 512 done, χ 1024 running 13 min | partial (rerun) |
| m4labels-J0.5_L128 | 17964110 | 80G | 23.7 GiB | L128 χ 256 done, χ 512 running | partial (rerun) |
| m4labels-J1.0_L48-128 | 17964111 | 80G | 72.4 GiB | L48 done to χ 1536; L64 done to χ 1024 (3045 s); had just started L64 χ 1536 | **L48, L64 final** (L64 needs no χ 1536, see below) |
| m4labels-ctrl_c3_0_J0.25_L48-96 | 17964112 | 64G | 64.0 GiB (= cap) | L48 done to χ 1536; **L64 OOM-killed in χ 1024** (wrapper moved on); L96 χ 256 done | **L48 final**; L64, L96 partial (rerun) |

The v1 wrapper did not stop on a killed size, so the control lost L64 χ = 1024 silently (`Killed` in `logs/17964112.err`)
and went on to L96. The v2 wrapper still moves on, but it logs `L=<L> exit=<rc>` after every size and the checkpoint
keeps every finished stage.

### Memory [numerical]

Peak RSS per (L, χ), from `sstat` MaxRSS and per-process RSS (`srun --overlap ps`) at 16:59–17:04 UTC:

| L | χ | peak RSS (GiB) | note |
|---|---|---|---|
| 48 | 1536 | 44.8, 45.3 | saturated: maxχ 1240–1355, truncation 1e−24; not representative of larger L |
| 64 | 512 | not isolated | steady RSS 10.5–13.7 during the Z = 2 stage; peak masked by L48 χ 1536 in the same job |
| 64 | 1024 | **72.4** | J = 1.0, whole stage (11 sweeps, 3045 s) |
| 64 | 1024 | > 64.0 | c3 = 0 control, OOM-killed |
| 96 | 512 | 23.1 | stage partly done; steady RSS 10–14 |
| 96 | 1024 | ≥ 45.0 | after 13 min, still rising |
| 128 | 512 | 23.3, 23.7 | stage partly done |

The peak is set by the two-site update temporaries (Heff, mixer, SVD), not the environments, so it depends mainly on χ
and only weakly on L (L96 and L128 at χ = 512 agree to 3 %). Between χ = 512 and 1024 it grows by 3–4× (≈ χ^1.6–2).
Projected peaks: χ = 1024 ≈ 72 GiB at L = 64 (measured) and 80–95 GiB at L = 96, 128; χ = 1536 ≈ 2.25× that,
i.e. ≈ 165 GiB at L = 64 and ≈ 180–210 GiB at L ≥ 96. Requests follow mem ≈ 2× projected peak: 150G for the L = 64
jobs, 180G for jobs with L ≥ 96 (the control is 180G because it includes L = 96).

**χ cap.** χ = 1536 at L ≥ 64 would need 330–420G at 2× its projected peak, i.e. most or all of a 384 GB node per
8-CPU job, so it is dropped (ladder 128 → 1024 for every v2 job). At L = 64, χ = 1024 already gives
|ΔS| = 3.7e−3 and truncation error 1.5e−6 (J = 1.0), inside the convergence filter. If L ≥ 96 is not converged at
χ = 1024, the next step is a single χ = 1536 job per size with ~350G (a whole node), not a ladder.

**Timing [numerical].** χ = 512 → 1024 cost 3.1× at L = 64 (972 s → 3045 s, J = 1.0), well below the χ³ = 8× rule.
χ = 512 stages: 0.26–0.33 h at L = 64 (per sector), 1.14 h at L = 96 (J = 0.5); χ = 256 at L = 128: 0.4–0.55 h.
The projections above use 3–4.5× per χ doubling.

### Checkpoint and resume

`m4c_dmrg.py --ckpt PATH` (set by `run_ladder.sh` to `~/cd-conjecture/ckpt/m4labels_20261211/<TAG>_L<L>.pkl` on
IAS) pickles every sector's MPS, the finished stage records, stage times and the RNG state after every finished
(χ, sector) stage (atomic write). The checkpoint code is the copy tested in `resume_test/` (kill -9 in one job and
scancel across jobs: Slurm 17964377, 17964383, both PASS, results bitwise identical to an uninterrupted run); after
promotion the in-job test was rerun on the production file (Slurm 17964402, `m4labels-resumetest-inproc-v2-20261211T170249Z`,
PASS, bitwise). The diff against the previous driver (kept as `resume_test/m4c_dmrg_nockpt_ref.py`) is bookkeeping only.

To resume a job that timed out or was killed:

1. `python3 tools/typhon/typhon.py fetch <run>` (keeps the finished stages locally).
2. Copy its recipe, keep TAG, J, c3, the χ list and the sectors **unchanged** (they are in the checkpoint fingerprint;
   a mismatch aborts), drop sizes whose JSON already has the last χ, and set each remaining size's budget to the hours
   left for it (`--budget-hours` counts from the restart).
3. `ssh ias-cluster 'squeue --me'` to make sure no job with that TAG/L is still running (two jobs must never share a
   checkpoint file), then submit under a fresh run name (e.g. `-v3-<UTC timestamp>`). The log prints
   `resume {"ckpt": ..., "done": {...}}` and continues from the next stage; the new `results/<tag>_L<L>.json`
   contains all finished stages.

The sizes finished in v1 (all L = 48; L = 64 at J = 1.0) have no checkpoints and need none.

**First production stages (15:48 UTC, [numerical], not yet filtered by `analyze_c.py`):**
* L=48, J=0.25: both sectors converged at χ=1024 (|ΔS| = 3e−4 in Z=0 and 1e−5 in Z=2, truncation error 2e−14).
  Z=2 is lowest (−0.45623677 vs −0.45277906). The CC fit gives c = 8.44 (Z=2) and 5.48 (Z=0).
* L=48, J=1.0, Z=0: converged at χ=1536 (|ΔS| = 3e−6). CC fit c = 4.73.
* Control c3=0, L=48: converged at χ=1536. The state is pure 1221 (the superposition start relaxed into it by
  χ=512). CC fit c = 4.10.

These L=48 profile fits sit well above any plausible c and differ between sectors. They are not conformal values at
this size, as the scoring thread found without K3. Only the L-dependence over 48–128 can say whether they settle.
At L=96 and 128 the χ=128–256 stages are far from converged (ΔS ≈ 0.27 at L=96, J=0.5, from χ=128 to 256).

**χ ladder:** v1: 128, 256, 512, 1024, 1536; v2: 128, 256, 512, 1024. Each stage runs 4–12 two-site sweeps with the
mixer (amplitude 1e−4, switched off after 6 sweeps), stops at ΔE < 1e−8 and ΔS < 1e−5, and has `svd_min` 1e−12. Each
size has a wall-clock budget, and the ladder stops early when the next stage is predicted to overrun it (last stage
time × (χ'/χ)³). Results are rewritten after every stage and, since v2, checkpointed, so a Slurm time-out loses only
the stage in progress.

**Convergence filter (`analyze_c.py`).** A size counts as converged only if, between its last two χ stages in the
ground sector, all of the following hold:

* max over block bonds |ΔS| < 0.01;
* |ΔE| < 1e−4·max(1, |E|);
* the last stage's truncation error < 1e−5.

The ground sector (0 vs 2) counts as resolved only if the sector gap exceeds both sectors' ΔE.

**c estimators.** Only converged sizes are used:

* Calabrese–Cardy fit S(x) = (c/6) ln[(2L/π) sin(πx/L)] + b on block bonds. Bonds fall at multiples of 8, so the
  period-8 Friedel oscillation at ν = 1/8 is sampled at a single phase. Two windows: all bonds except the outermost
  on each side, and the central half.
* Midpoint pairs c = 6 ΔS_mid / Δln L between consecutive sizes.
* A slope fit of S_mid against ln L over all converged sizes.

A c is assigned for a J only if the three agree within 10 % over at least three converged sizes and the CC fit does
not drift with L.

## What the production runs decide

1. **Convergence.** Does the K3 model's entanglement converge in χ (|ΔS| < 0.01) at L = 64–128? Without K3 the
   scoring thread's L ≥ 64 all-residue states never did.
2. **Central charge.** If converged, does a size-stable c emerge at J = 0.25, 0.5 or 1.0, and is it near 1
   (charge only, labels locked or gapped), 2 (two-residue paired liquid), or 4 (all-residue liquid)? The mix of
   compositions (⟨n_a⟩ per stage) says which residues take part.
3. **Effect of the omitted term.** The c3 = 0 control at J = 0.25 runs with the same code, sectors and filters.
4. **Ground sector.** At L = 48 and J = 0.1 the K3 ground state sits in Z = ±2 (2121 / 1212 dominated) and not in
   the no-K3 winner's sector 0 (1221). The runs record whether this persists with L and J.

Caveat, carried over from the scoring thread [proved there]: at J = 0 each residue word is t × a graph Laplacian
(RK, z = 2), so at small J and accessible sizes entanglement is dominated by label-counting entropy and a non-CFT
charge sector. A converged S profile with an L-dependent "c" is a negative result for conformality at these sizes,
not a measurement of c.
