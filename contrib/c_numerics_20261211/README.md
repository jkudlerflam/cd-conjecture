# Measuring c numerically for the d = 8 family and qubit candidates (WIP)

Started 2026-12-11. Sal Pace (GitHub salpace), with Claude Opus 5.5 (a team of agents) doing the computation and
write-up. First round complete; adversarial pass recorded in [adversary/ATTACK.md](adversary/ATTACK.md) and its corrections applied. Nothing here has had human review.

## Goal

Build a calibrated numerical pipeline (exact diagonalization, DMRG, entanglement and finite-size-spectrum fits) for the
central charge, and use it to test whether c actually grows with the family parameter n for the eight-state family
([d8_wall_band_20261204](../d8_wall_band_20261204/README.md)) and its compiled qubit versions
([qubit_fixed_range_compiler_20261210](../qubit_fixed_range_compiler_20261210/README.md)), then for small-range qubit
candidates elsewhere in contrib/. Every number carries an error bar; any candidate whose c clearly saturates is flagged.

## Findings (first round, after the adversarial pass)

1. **Eight-state family, logical band [exact, numerical].** The free logical model reproduces the certified counts
   (F = 2, 3, 2, 3, 4, 6 at n = 2, 3, 4, 5, 6, 10; 9 at the n = 11 chiral member) and its entropy slope does reach F_n/3
   with no saturation, verified directly at n = 2 and 3 (slope 3.000 at n = 3 on blocks of 8000 to 16000 cells). The
   crossover length is large: about 1.7·10³ cells (n = 2) and 3·10³ (n = 3); below it c is over-read, by up to an order
   of magnitude for n ≥ 6. So growth of c with n is real in the free band but invisible to any finite chain beyond n ≈ 3.
   [effective_d8](effective_d8/README.md)
2. **Interactions [numerical, heuristic].** The first microscopic interaction at n = 2 contains a genuine intra-cell
   attraction about 2.5·10⁹ v_F per unit g², so the free picture needs g ≲ 10⁻⁴. In one-orbital band proxies the
   F = 3 Fermi set of the real (resonant) members loses entropy at V = 0.5 and is fully gapped at V = 1 bandwidth;
   F = 4 is gapped at V = 1; F = 2 survives |V| ≤ 1. The nonresonant members are out of numerical reach.
3. **Literal eight-state bond [numerical].** Implemented and verified; no c is claimed. At relaxed controls with U = 20 a
   Q-mediated orbital potential ≈ 0.9 λg²/U² dominates the band; at the band-favourable points the DMRG did not find the
   Fermi sea (seeding failure, per the adversary). For n = 3 the slow scale is below double precision.
   [micro_d8](micro_d8/README.md)
4. **Compiled qubit chain [numerical, exact to 10⁻¹²].** The range-16 compilation of the literal bond reproduces 8 copies
   of the parent spectrum on rings L = 16, 24, 32 and the frozen-defect degeneracy on L = 17, 18, 20, 23. Its c is the
   parent's by theorem. [qubit](qubit/README.md)
5. **Small-range qubit candidates [numerical].** Range-10 wall-spacing chain: c = 1 (λ = 0) and c = 2 (λ = J) by exact
   reduction, open-chain readings 1.54 and 1.71 approaching 2 from below; the family p → c = p − 2 needs range 2p + 2, so
   **c saturates at fixed range** (c ≤ 2 at range ≤ 10). The δ = 1/8 "slopes 3.06 / 2.60" are a finite-size artefact,
   bulk c ≈ 1. The four-term chain at δ = 3/16, h = 1.783 reads c = 2.00 ± 0.12 by an independent iDMRG.
6. **Estimators [numerical].** Ring entropy is the reliable multi-mode estimator once L·δk_min ≳ 50; open chains are
   biased low by an amount growing with F; Casimir fits give Σ c_a v_a and fail for generic Fermi momenta.
   [pipeline](pipeline/README.md)

## Workstreams

| Folder | Workstream |
|---|---|
| `pipeline/` | Estimators for c (open-chain and ring entropy, iDMRG finite-entanglement scaling, Casimir and tower fits) calibrated on exact controls, including several modes with unequal velocities. |
| `micro_d8/` | DMRG on the literal eight-state bond in its exact wall sector, at small n and parameters where the band scale is resolvable. |
| `effective_d8/` | The logical band model of the eight-state family, free and with interactions, c versus n. |
| `qubit/` | Compiled qubit check of the d = 8 member, and calibrated c for small-range qubit candidates. |
| `adversary/` | Attempts to break each claim before it is reported. |

## Hypotheses to keep in view

* The compiled qubit chain has exactly the parent's low spectrum on compatible rings (proved, REPORT §9.240), so its c
  per pure vacuum equals the parent's; numerics on it are a check of the compiler, not new evidence on c.
* At the theorem's controls (g = t, λ = t⁵, U = t⁻³⁰, D = 4096, band scale t¹²) the hierarchy is far beyond double
  precision. Microscopic runs use relaxed controls and say so; they test whether the mechanism survives at fixed,
  moderate couplings, which is the open infrared question, not the theorem's regime.
* With unequal velocities the Casimir ground-energy term measures Σ_a c_a v_a / 2 per chirality, not c; entanglement entropy measures c directly.
