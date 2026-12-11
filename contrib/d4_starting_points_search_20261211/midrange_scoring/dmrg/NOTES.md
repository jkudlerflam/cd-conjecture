# DMRG of the s=1 word model (qubit_midrange_labels Round 2 item 13)

Status: WIP

Claude Opus 5.5 (numerics agent), 2026-12-11. Tags: [numerical] = computed here; [heuristic] = interpretation.

## Model and method
* `occmodel.py`: site-level terms. Hard-core bosons on L sites, H = 2t n + V(g) pair terms (s=1 contacts) + U·n_x n_{x+g}
  (g forbidden) − t·hops by m − J·XL − Js·XS (q=3) − J2·X02 (q=1), each move b†b†bb times projectors (1−n_s) on the
  spectator sites at forbidden distance from exactly one of {initial, final} occupied sets. Then T and T† both map
  allowed → allowed, H is block diagonal in allowed/forbidden, and the allowed ground state is exact once U lifts
  the forbidden block (checked by U = 5t vs 10t; large U, e.g. 100t, only hurts Lanczos conditioning).
* `occblock.py`: same terms, blocked into MPS sites of bs = 8 (q=1) / 9 (q=3) physical sites (basis = internally
  allowed block configurations, d = 19 / 31). Every move (span ≤ 10) then changes at most two adjacent MPS sites.
  m U(1) charges (one per residue). Unblocked two-site DMRG got stuck (moves span 3+ sites); the blocked one does not.
* `ed_open.py`: independent ED (configuration lists, amodel-style moves on consecutive pairs, full gap check).
* `dmrgrun.py`, `prod.py`: TeNPy 1.1.1 two-site DMRG, chi schedule, residue-count correlations.
* `ed_open.py` + `validate.py` / `validate_ring.py`: validation (table below). `calib.py`: c calibration.
  `analyze.py` → `results_table.md`. Data: `data/*.json` (per composition: chi history with max truncation error,
  full entanglement profile at block bonds, residue-count profile and same-residue block correlations).

## Validation [numerical]
| check | q | L | composition | J | U/t | ED dim | chi | E_ref/t | E_DMRG − E_ref (units t) |
|---|---|---|---|---|---|---|---|---|---|
| ring: site MPO (periodic DMRG) vs allmix/amodel.py (min over T^m momenta) | 1 | 24 | 1101 | 0.25 | 100 | – | 20 | -0.70710678 | -7.8e-16 |
| ring: site MPO (periodic DMRG) vs allmix/amodel.py (min over T^m momenta) | 1 | 32 | 1111 | 0.1 | 100 | – | 112 | -0.36295762 | 5.1e-12 |
| ring: site MPO (periodic DMRG) vs allmix/amodel.py (min over T^m momenta) | 1 | 32 | 0202 | 1.0 | 100 | – | 39 | -2.95245146 | 2.7e-15 |
| ring: site MPO (periodic DMRG) vs allmix/amodel.py (min over T^m momenta) | 3 | 24 | 121 | 0.25 | 100 | – | 35 | -0.85360199 | -1.9e-15 |
| ring: site MPO (periodic DMRG) vs allmix/amodel.py (min over T^m momenta) | 3 | 30 | 221 | 0.1 | 100 | – | 167 | -0.28258828 | 1.3e-14 |
| open: block MPO DMRG vs ed_open.py | 1 | 32 | 1111 | 0.1 | 5 | 625 | 87 | 0.43211303 | 1.3e-14 |
| open: block MPO DMRG vs ed_open.py | 1 | 32 | 1111 | 0.1 | 10 | 625 | 87 | 0.43211303 | 1.3e-14 |
| open: block MPO DMRG vs ed_open.py | 1 | 48 | 2111 | 0.25 | 5 | 18432 | 380 | -0.41843448 | 8.9e-16 |
| open: block MPO DMRG vs ed_open.py | 1 | 48 | 2111 | 0.25 | 10 | 18432 | 380 | -0.41843448 | 8.3e-16 |
| open: block MPO DMRG vs ed_open.py | 1 | 48 | 0303 | 1.0 | 5 | 7056 | 255 | -3.42787306 | 1.0e-14 |
| open: block MPO DMRG vs ed_open.py | 1 | 48 | 0303 | 1.0 | 10 | 7056 | 255 | -3.42787306 | 4.4e-15 |
| open: block MPO DMRG vs ed_open.py | 1 | 56 | 2211 | 0.1 | 5 | 164025 | 384 | 0.02225239 | 5.7e-09 |
| open: block MPO DMRG vs ed_open.py | 1 | 56 | 2211 | 0.1 | 10 | 164025 | 384 | 0.02225239 | 6.0e-09 |
| open: block MPO DMRG vs ed_open.py | 3 | 36 | 222 | 0.1 | 5 | 5342 | 384 | 0.47408578 | 2.9e-11 |

Also: TeNPy `ExactDiag` of the block MPO equals `ed_open.py` spectra (lowest 2 levels, to 1e-8) for q=1 L=24
(1,1,0,1), (1,1,1,0). Couplings: J2 = J (q=1), Js = J (q=3), s=1 contacts as in ALLMIX §2; amodel conventions
(−J·forward − J·reverse, unit amplitudes) reproduced to ≤5e-12. U = 5t vs 10t: identical to 1e-13 (block
diagonality), so there is no O(t²/U) bias. Large U (100t at q=3, i.e. 4300 in absolute units) spoils DMRG
convergence (Lanczos conditioning), hence U = 5t in production.
