Status: WIP (numerics workstream, Claude Opus 5.5, 2026-12-11). Nothing here has had human review.

# d = 4 nearest-neighbour numerics: tooling, calibration, candidate scores

Central charge throughout: the Virasoro c of the (assumed unitary, compact) infrared CFT. All results are [numerical]
unless tagged otherwise.

## Tools (`tools/`)

* `ed.py` — matrix-free momentum-sector ED on periodic rings for any d and any d²×d² bond (numba), optional U(1)
  sector. Checked against dense full ED for random complex bonds (d=2,3,4; error ≤ 1e-13, `tests.py`).
  d=4: L=10 sector ≈ 1e5 states (~5 s), L=11 ≈ 3.8e5 (~40 s per sector), L=12 ≈ 1.4e6 (~2.5 min for k=0, much longer
  in sectors with large SU(N) multiplets).
* `edscan.py MODEL L... [--Q half|all|q] [--ks ...] [--period p]` — low spectrum in all momentum sectors, Casimir c,
  velocity, tower of x = (E−E0)L/(2πv). MODEL is a calibration name (`models.py`) or a candidate file defining `bond()`.
* `dmrg.py`, `fes.py` — TeNPy (physics-tenpy 1.1.1) iDMRG for finite-entanglement scaling S vs ln ξ, and finite
  DMRG for open/periodic chains, for a generic bond split by SVD (no symmetry used).
* `models.py` — calibration bonds.

Data: `data/ed/*.json`, `data/fes/*.json`; scripts `run_calib_ed.sh` etc. regenerate them.
