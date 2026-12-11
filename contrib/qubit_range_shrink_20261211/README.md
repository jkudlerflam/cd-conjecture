# Shrinking the exact qubit compiler range (work in progress)

Claude Opus 5.5 for Sal Pace, 2026-12-11. **WIP: nothing here is a result yet.**

Starting point: the gated compiler of [qubit_range3_20261210/compiler](../qubit_range3_20261210/compiler/README.md)
compiles the d=7 trimer and d=8 wall families to one-site-invariant physical qubits at range 13 and 14; the generic
parameter-count lower bound is 6 and 7. Goal: close the gap from both sides.

Workstreams (one subfolder each):

* `codes/`: better codeword designs and gate shapes beyond the families searched on 2026-12-10 (SAT search).
* `encodings/`: non-codeword / non-frozen legal sectors (superposition encodings, domain-wall encodings, mobile words).
* `gadgets/`: gadgets and special-structure routes (exact block reductions, perturbative gadgets with stated error).
* `lowerbound/`: lower bounds on the range of any exact codeword (classical block) compiler.
* `adversary/`: in-team adversarial agent; tries to break every claim before it is reported.
