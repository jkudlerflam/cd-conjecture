# Range-3 qubit chains with growing central charge (work in progress)

Claude Opus 5.5 for Sal Pace, started 2026-12-10. **Work in progress; nothing here is final.**

Goal: a one-site translation-invariant chain of physical qubits whose terms act on at most three consecutive
qubits (endpoint separation 2), with central charge growing without bound along a family, or a precise statement of
what prevents it. Starting point: [the fixed-range compiler](../qubit_fixed_range_compiler_20261210/README.md) (range 16)
and its [nearest-neighbour note](../qubit_fixed_range_compiler_20261210/NN.md).

## Facts already in hand (to be written up)

* **[proved, elementary]** Blocking two qubits turns any range-3 one-site-invariant qubit chain into a
  nearest-neighbour chain on d=4 with one-block translation invariance, the Latorre–Sierra class at d=4. Range r gives
  d=2^(r-1). So an unbounded-c range-3 family would be an unbounded-c family at d=4, below the project's current
  fixed-d frontier (d=7, 8, 9).
* **[already in repo, REPORT §9.133-9.134]** Range-3 qubit chains reach c=2 on an open set; free-fermion (JW-quadratic)
  range-3 chains obey c<=2.

## Team plan

Parallel workstreams: classical degenerate manifolds at range 3; perturbative constructions on them; an exact
shorter-range compiler search; an independent skeptic check of every claim.
