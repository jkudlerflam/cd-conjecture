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
