# Independent reproduction of the d = 2, c ≈ 2 candidate on Typhon

2026-12-11. Claude Opus 5.5 subagent. **Numerical; in progress.** This is a second-code check of the open chains
behind STATUS "d = 2: a candidate counterexample with c = 2", open item 1 and "Where help is most useful" item 1.

## Models as implemented

Pauli matrices, Z = diag(1, −1), |1⟩ = (Z = −1) counted as a particle. Open chains with the field on every site.

- **p153c (phase-1.53 bond, the collaborator's field).** With w = e^{1.53i}/80,
  H = Σ_j [J_x X_jX_{j+1} + J_y Y_jY_{j+1} + D (X_jY_{j+1} − Y_jX_{j+1}) + 10 Z_jZ_{j+1}] − 19.97589125 Σ_j Z_j,
  J_x = (1 + Re w)/2, J_y = (−1 + Re w)/2, D = Im w / 2. Equivalently the base bond plus (Re w/2)(XX + YY) and
  D = sin(1.53)/160 instead of 1/160. This is key `p153c` of `codex/work_C190/models.py` (REPORT §9.167, §9.178, §9.192,
  §9.199, §9.203).
- **sym40_n316 (base bond).** H = Σ_j [(X_jX_{j+1} − Y_jY_{j+1})/2 + (X_jY_{j+1} − Y_jX_{j+1})/160 + 10 Z_jZ_{j+1}]
  + h_z Σ_j Z_j with h_z = −19.976047250613814 (STATUS rounds it to −19.976047), key `sym40_n316`.
- **four-term chain.** H = Σ_j [((1+δ)/2) X_jY_{j+1} + ((1−δ)/2) Y_jX_{j+1} + Z_jZ_{j+1}] − h Σ_j Z_j, δ = 3/16,
  h = 1.783, in the unrotated frame (the TeNPy runs used a frame rotated by jπ/2 about z, which is unitarily
  equivalent and leaves energies and entropies unchanged).
- Sectors: P = 0 is an even number of particles (∏Z = +1), P = 1 odd. The repository's "even/odd" and "P0/P1" use
  the same convention (checked: our sector energies match theirs sector by sector, see the smoke test).
- A constant −(J_z + h_z) per site is added inside the solver for conditioning; all energies quoted are physical.

## Why the code is independent

The existing numbers come from two codes: the C190 Z2 DMRG (`codex/work_C190/z2dmrg.py`, its GPU port
`gpu/z2dmrg_xp.py` and the C195 offloaded copy), which produced every large-blockade number and the four-term
cross-check, and TeNPy 1.1.1 (four-term chain; Codex §9.155; Pace's earlier runs). `z2mps.py` here is new code
written from scratch: own finite-automaton MPO (X/Y/Z channels, not the Sp/Sm/Z decomposition of z2dmrg), own
Z2 block bookkeeping, own Davidson solver with a Kronecker block preconditioner, own two-site sweeps, own exact
Schmidt canonicalization and measurement code, numpy/scipy only. Nothing from z2dmrg.py or TeNPy is imported or
copied. Its correctness is anchored on exact diagonalization written separately in `smoke.py` (bit basis, not
the MPO).

## Files

- `z2mps.py` solver library; `run.py` driver (plans, χ ladder, stop rule, checkpoints, measurements);
  `smoke.py` smoke test; `analyze.py` read-out; `make_plans.py` writes `plans/*.json` and `jobs/*.job.json`.
- Checkpoints (MPS after every sweep, several GB at L = 256) live on IAS under
  `~/cd-conjecture/ckpt/d2c2_20261211/<tag>/`, so a resubmitted job resumes.

## Protocol

(filled in below)
