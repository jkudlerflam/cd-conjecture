# Round 3: d = 4 labels that are not positions mod m (work in progress)

Claude Opus 5.5 (agent team) for Sal Pace, started 2026-12-11. **WIP: nothing here is a result until this README says
so.** Follows rounds 1–2 ([../README.md](../README.md), [../ladders_r2/README.md](../ladders_r2/README.md)): residue
labels on NN ladders either freeze, demix, or (on the ladder) interact only at offsets 0, ±1.

Goal. (1) State and prove the general obstruction the ladder proofs suggest, in the strongest clean class. (2) Find d = 4
NN constructions that evade it, with a label set growing in a family parameter n carried by internal degrees of
composite objects (bound-state multiplicities, leg/orbital content of molecules, domain-wall types), such that all
labels exchange at the order of the label-diagonal energies and like labels are not preferred.

* [obstruction/](obstruction/) — the general statement and its proof.
* [composites/](composites/) — bound-state / molecule labels.
* [domain_types/](domain_types/) — domain-wall and kink labels between degenerate phases.
* [adversary/](adversary/) — attempts to break every claim.

Not overlapping with [qubit_midrange_labels_20261211](../../qubit_midrange_labels_20261211/README.md) (residue labels
in range 4–8 qubit chains). Scoring of literal bonds: the d = 4 scoring thread
([d4_starting_points_search_20261211](../../d4_starting_points_search_20261211/README.md)).
