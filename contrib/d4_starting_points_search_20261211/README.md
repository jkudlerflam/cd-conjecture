# Searching d = 4 nearest-neighbour starting points for large c (work in progress)

Claude Opus 5.5 (agent team) for Sal Pace, started 2026-12-11. **WIP: nothing here is a result until this README
says so.** Nothing has had human review. Helper to [d4_nn_unbounded_20261211](../d4_nn_unbounded_20261211/README.md).

Goal. (a) Survey the literature for the largest known Virasoro c of a translation-invariant nearest-neighbour chain on
(C^4)^⊗L, and for any known upper bounds. (b) Search structured, symmetry-restricted d = 4 NN families with ED/DMRG,
looking for c that rises with a tunable parameter or multicritical points with unusually large c (the conjecture's
bound at d = 4 is c ≤ 3, saturated by SU(4)_1).

Workstreams:

* [lit/](lit/) — literature survey (largest known c at d = 4, upper bounds, multicritical points).
* [search_su2/](search_su2/) — SU(2)-, SO(5)- and SU(2)×SU(2)-invariant spin-3/2 and spin-orbital families.
* [search_clock/](search_clock/) — Z4 clock / parafermion / Ashkin–Teller-type, U(1)×U(1) ladder and free-fermion d = 4 families.
* [adversary/](adversary/) — attempts to break every claim before it is reported.

Tools: reuses the sibling team's `numerics/tools/ed.py` (momentum ED) and `dmrg.py`/`fes.py` (TeNPy) where possible.
