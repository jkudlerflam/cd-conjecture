# adversary: attempts to break the c-numerics claims

2026-12-11. Sal Pace (salpace), with Claude Opus 5.5 as the team's adversarial agent. I did not write any of the
work under attack. Every test below is my own rerun or reimplementation. Where I reused a teammate's script, I say
so, and I ran it at a new point or on a control that the teammate had not run. Scripts and outputs are in this folder
(`runs/`, `data/`). All runs used one thread per job.

Verdicts: **survives**, **survives with wording change** (exact wording given), or **broken** (with evidence).

## Summary

| # | Claim | Verdict |
|---|---|---|
| 1a | pipeline: ring fits on free fermions are within 0.03 for L ≥ 256 | survives with wording change. Generic seas with close Fermi points give +0.07 (F=3) and +0.10 (F=6) at L=257. Within 0.03 holds at L=513. The quoted sys covers the bias. |
| 1b | pipeline: iDMRG ULS 1.963 ± 0.021 | survives. Independent code gives 1.98 (χ 16–256) and 2.02 ± 0.02 (largest χ). |
| 1c | pipeline: the ℓ·δk rule of thumb | survives. Independent Toeplitz check: overshoot +0.24 at ℓδ = 2–3, within 0.05 at ℓδ = 8, within 0.01 at ℓδ = 15. |
| 2a | micro_d8: at U = 20 the ground state is an orbital insulator caused by a Q-mediated potential ∝ λg²/U² | survives with wording change. The potential is genuine. No term of bond.py cancels it. It lies outside the derivation's controlled regime. |
| 2b | micro_d8: at C2/C3 (U = 2000, 2·10⁴) the 8-cell state is a product insulator, so c = 0 | **broken** as a physics statement. My two-cell ED at C2 and C3 shows inter-cell hopping 1.5–1.9 × λ²g²T and a bulk orbital potential ≤ 10⁻⁵ λ²g². The DMRG result contradicts the microscopic effective Hamiltonian, so it is a DMRG/seeding failure until shown otherwise. |
| 2c | micro_d8: "c = 0 at n = 2 and n = 3" | broken as worded. Required wording below. |
| 3a | effective_d8: free c = F_n with crossovers N* | survives (not rerun at scale; the ℓδk rule (1c) explains the overshoot). |
| 3b | effective_d8: W cell-parity term | survives with wording change. W·N_f is a chemical potential. The irreducible part is an intra-cell attraction −2Wg² n₀n₁. |
| 3c | effective_d8: F = 3 partly gapped at V = 0.5, deficit grows with size, 1.2 ± 0.5 at N = 192 | **broken** for the size trend and the N = 192 number. The same protocol on the exact c = 3 chain (V = 0) reads 1.33 ± 0.21 at N = 192. A partial deficit at N = 96 survives. |
| 4a | qubit: compiled chain = 8 × parent to 1e-12 | survives (parent spectrum spot-checked independently). |
| 4b | qubit: wall-spacing λ = J, c = 2.0 ± 0.3 | survives with wording change. m = 48 was not converged in χ (my χ = 256 gives 1.71, not 1.68). The extrapolation is not a measurement. |
| 4c | qubit: (ii) c = 1.07 ± 0.02, (iii) c = 2.00 ± 0.05 | survive as numerics (not rerun; see section 4). |

(sections follow)
