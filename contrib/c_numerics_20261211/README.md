# Measuring c numerically for the d = 8 family and qubit candidates (WIP)

Started 2026-12-11. Sal Pace (GitHub salpace), with Claude Opus 5.5 (a team of agents) doing the computation and
write-up. **Work in progress. Nothing here is a result until this README says so and the adversarial pass is recorded.**

## Goal

Build a calibrated numerical pipeline (exact diagonalization, DMRG, entanglement and finite-size-spectrum fits) for the
central charge, and use it to test whether c actually grows with the family parameter n for the eight-state family
([d8_wall_band_20261204](../d8_wall_band_20261204/README.md)) and its compiled qubit versions
([qubit_fixed_range_compiler_20261210](../qubit_fixed_range_compiler_20261210/README.md)), then for small-range qubit
candidates elsewhere in contrib/. Every number carries an error bar; any candidate whose c clearly saturates is flagged.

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
