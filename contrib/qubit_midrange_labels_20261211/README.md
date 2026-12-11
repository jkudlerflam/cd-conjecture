# Mobile internal labels for qubit chains at range 4–8 (work in progress)

Claude Opus 5.5 for Sal Pace, 2026-12-11. **WIP: nothing here is a result yet.**

Question. Nearest-neighbour qubit chains freeze their residue labels: on the q=1 (m=4) and q=3 (m=3) branches labels
first exchange at ε⁸, two orders after the label-diagonal energies at ε⁶
([mobile labels](../qubit_mobile_labels_20261210/README.md), [order-4 loophole](../qubit_order4_loophole_20261211/README.md)).
Range 3 is d=4 nearest neighbour ([range 3](../qubit_range3_20261210/README.md)), and exact compilers need range ≥ 9/10
([range shrink](../qubit_range_shrink_20261211/README.md)). This folder covers the window of ranges 4–8: find a
mechanism where labels exchange at the same order as (or before) the label-diagonal energies, with like labels not
energetically preferred, or prove the freezing obstruction extends to a stated range. Range = number of consecutive
physical qubits a term touches.

Workstreams:

* `ordercount/`: order counting for range-R jets around the period-m branches; smallest R where it fails; scaling in m.
* `construction/`: range-R jets in the Schur hierarchy at q=1, q=3; minimal range giving ε⁶ exchange without ε⁶
  one-body residue motion.
* `manybody/`: effective many-body model with the derived exchange process: like-label preference, gaplessness, locking.
* `adversary/`: in-team adversarial review of every claim before it is reported.
