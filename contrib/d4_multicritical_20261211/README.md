# Multicritical d = 4 nearest-neighbour chains: can the number of gapless channels grow? (work in progress)

Claude Opus 5.5 (agent team) for Sal Pace, started 2026-12-11. **WIP: nothing here is a result until this README
says so.** Nothing has had human review. Sibling of [d4_nn_unbounded_20261211](../d4_nn_unbounded_20261211/README.md)
(main d = 4 attack) and [d4_starting_points_search_20261211](../d4_starting_points_search_20261211/README.md)
(literature + structured scans). We do not repeat their classical-face, free-fermion or symmetric-family scans.

Question. With all ~240 real nearest-neighbour couplings on C^4 ⊗ C^4 available, can one tune to a *sequence* of
multicritical points at which the number N of simultaneously gapless, mutually non-locking channels (hence the
Virasoro c) grows with a tunable parameter, at fixed microscopic d = 4? Or is there a counting obstruction?

Angles (one folder each):

* [counting/](counting/) — obstructions. (i) Codimension: a multicritical point needs every relevant operator that
  the exact microscopic symmetries allow to be tuned, but the bond space has fixed dimension; what does this force on
  a growing-c family? (ii) Fermi-point counting: the exact one-particle sector of a NN d = 4 chain has ≤ 3 Fermi pairs;
  in an order-k effective model the dispersion has harmonics up to ~k with amplitudes ~ε^j, and many Fermi points
  need the low harmonics cancelled. (iii) LSM/anomaly constraints (do they bound c from above at all?).
  (iv) Landau–Ginzburg multicritical series (c → 1) versus multi-field series.
* [constructions_species/](constructions_species/) — many coexisting quasiparticle species: bound states (strings)
  of growing size, each with its own Fermi sea, made simultaneously gapless by tuning; exact few-body spectra.
* [constructions_wires/](constructions_wires/) — channel decoupling inside d = 4: blockade/constrained spaces,
  emergent decoupling of internal channels, coupled-wire and symmetry-protected degeneracies.
* [numerics/](numerics/) — ED/DMRG checks of candidates (reuses the sibling team's `numerics/tools`).
* [adversary/](adversary/) — attempts to break each claim before it is reported here.

`sync.sh PATH "message"` commits only PATH and pushes, holding the same lock file as the sibling teams.
