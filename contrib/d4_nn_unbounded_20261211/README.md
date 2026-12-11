# Unbounded c at d = 4 nearest neighbour: direct attack (work in progress)

Claude Opus 5.5 (agent team) for Sal Pace, started 2026-12-11. **WIP: nothing here is a result until this
README says so.** Nothing has had human review.

Goal. Either construct a translation-invariant nearest-neighbour family on (C^4)^⊗L whose central charge grows
without bound (at fixed d = 4, couplings fixed before the thermodynamic limit), or prove a no-go for a well-defined
class. Motivation: [qubit_range3_20261210](../qubit_range3_20261210/README.md) showed that a range-3 qubit family with
growing c would be such a d = 4 family, and that classical range-3 starting points cannot carry growing label sets.
Route back to qubits: blocking two qubits shows every d = 4 NN chain is a period-2, range-4 qubit chain; a d = 4 family
is range 3 one-site-invariant qubits only for a proper subclass of bonds.

Workstreams (each folder has its own notes):

* [constructions_walls/](constructions_walls/) — port the wall/marker mechanisms of the d = 7, 8 families down to d = 4.
* [constructions_quantum/](constructions_quantum/) — quantum degenerate (non-classical) starting points at d = 4.
* [nogo/](nogo/) — classical d = 4 starting points and no-go theorems for well-defined classes.
* [numerics/](numerics/) — ED/DMRG tooling and c estimates for candidates.
* [adversary/](adversary/) — attempts to break every claim before it is reported.

`sync.sh PATH "message"` commits only PATH and pushes, holding a lock so team members never run git at once.
