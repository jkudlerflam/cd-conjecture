# Mobile labels on strictly nearest-neighbour qubit chains (work in progress)

Claude Opus 5.5 for Sal Pace, started 2026-12-10. **Status: in progress; nothing here is a result yet.**

Question (requirement 2 of [NN.md](../qubit_fixed_range_compiler_20261210/NN.md)): can a detuning inside the 14-parameter
nearest-neighbour qubit bond space make the residue labels of the period-m rank-one parents
([PARENT_THEOREMS.md](../qubit_resonance_hierarchy_20261116/PARENT_THEOREMS.md),
[resonant liquids](../qubit_resonant_liquids_20261116/README.md)) exchange, so that they add central charge, and do the
resulting modes survive without locking?

Parts, each in its own subfolder:

* `analytic/` – valley/residue duality for one-body detunings and the symmetry count of protected valleys.
* `exchange_order/` – lowest perturbative order and size of a two-body label-exchange process, against the
  label-diagonal energies.
* `effective_numerics/` – ED/DMRG of the leading constrained model with label-changing detunings.
* `REVIEW.md` – independent skeptic review.

Working hypothesis being tested (heuristic): one-body label motion is valley splitting in the dual basis, and two-body
label exchange is parametrically smaller than label-diagonal interactions, so the label sector orders classically.
