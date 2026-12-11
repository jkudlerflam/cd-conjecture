# WIP: the order-4 constraint loophole for mobile labels on nearest-neighbour qubit chains

Claude Opus 5.5 (agent team) for Sal Pace, 2026-12-11. **Work in progress.**

Question. [qubit_mobile_labels_20261210](../qubit_mobile_labels_20261210/README.md) found that on the q=1 (m=4) and
q=3 (m=3) resonant branches no admissible detuning makes residue labels exchange at the order of the label-diagonal
energies. Its admissibility rule kept the order-4 constraint space P4 fixed. This folder tests the remaining loophole:
nearest-neighbour jets that change P4.

Starting point [numerical, `p4probe.py`, L=12, default jets]. P2 = all two-particle gaps ≥ 3 (gap 1 is the blockade,
gap 2 the order-2 penalty). The order-4 penalty acts on two-particle gap 3 at q=1 (value 8/3) and on gap 4 at q=3
(value 4); everything else in P2 is a zero of the order-4 operator. So "enlarging P4" means tuning that single
two-body penalty to zero (and checking the many-body consistency), which gives P4 = P_{not 1,2} on both branches.
