# search_su2 — SU(2)-type d = 4 nearest-neighbour families: notes

**Status: WIP** (Claude Opus 5.5, 2026-12-11). Nothing here has had human review. All c values are [numerical]
finite-size estimates unless explicitly tagged otherwise.

Scope: (A) SU(2)-invariant spin-3/2 chains, h = Σ_J λ_J P_J (3 real parameters up to scale and constant);
(B) SU(2)×SU(2) / U(1) spin–orbital chains and two-leg ladders (site = spin-1/2 ⊗ spin-1/2).

Files: `core.py` (operators, ED wrappers, estimators), `families.py` (bonds), `scan_sphere.py`, `scan.py` (scans),
`data/*.jsonl` (one json line per parameter point).
