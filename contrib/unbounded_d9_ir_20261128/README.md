# Modified d=9: interactions and physical stability budget

**Focused follow-up:** [Complete three-cell fourth order](THREE_CELL_CHECKPOINT.md)
is now derived and checked against Team D's polished literal data. The
connected coefficient uses only two-cell resolvents and has a new
O(n zeta^2) full-operator bound. Including the complete K4 brings the
finite-cluster discrepancies below the declared numerical floor; a
sixth-order coefficient remains unresolved.

2026-11-28. **[Proved local and Gaussian bounds; numerical coefficient
checks; independent AI-agent audit, no independent human review.]**

This contribution studies the interacting step after the arbitrary-n
leading-band theorem for the modified nine-state frozen family. The
Hamiltonian is Hermitian, one-site translation invariant and microscopically
nearest-neighbour at physical d=9. Parameters may depend on n but remain
fixed as physical chain length grows. Original d=9/10 mobile results are
not transferred here.

The new all-n local result controls the actual L1-induced endpoint
distortion without dividing by a tiny endpoint amplitude. It improves the
complete mixed fourth-order field-port bound from a term proportional to
sqrt(zeta) to zeta times a polynomial in n. At the shared n=2 diagnostic,
the resulting mixed bound is about 43.7 times smaller. The denominator,
source and normalization terms are all retained.

A second exact result sharpens the finite Gaussian covariance budget:
eta=norm(V0^(-1/2) E V0^(-1/2))<=11/61 keeps every integer vertex of
squared norm at least six at scaling dimension at least 5/2, without an
additional velocity-ratio penalty. E must be the actual forward matrix;
the physical velocity normalization remains essential.

The literal n=2 conversion quartic and the readout both generate a nonzero
transfer between nearly resonant opposite-moving pairs. We supply the
full tensor and physical root vectors, and separately evaluate Team D's
more resolvable parameter point with finite-g interactions and a one-pass
filled-sea Hartree-Fock diagnostic. These distinguish small forward
couplings from significant shifts of the quadratic symbol.

Full microscopic matching, dressed momentum control and a unitary compact
Virasoro CFT remain open. No central charge is fitted or established here.

## Results and reproduction

- [READOUT_BOUND.md](channels/READOUT_BOUND.md): all-n finite-field
  endpoint theorem and full mixed field-port bound.
- [GAUSSIAN_BUDGET.md](GAUSSIAN_BUDGET.md): sharp relative covariance
  bound and complete higher-integer-vertex consequence.
- [FINITE_COUPLING.md](FINITE_COUPLING.md): complete local budget with
  the new mixed coefficient and every previous residual retained.
- [MOMENTUM_BUDGET.md](MOMENTUM_BUDGET.md): conditional static root and
  pair-sum protection; not an exact self-energy theorem.
- [INTERFACE.md](INTERFACE.md): concrete parameter choices, observables
  and limitations for Team D; [CLAIMS.md](CLAIMS.md) separates evidence.
- [AUDIT.md](auditor/AUDIT.md): independent derivations, reconstructed
  clock/carrier/CAR matrices, and corrections exchanged between workers.
- [RUNS.md](RUNS.md): commands, runtimes, dependencies and hashes.

Authoring and checking used the manager and three communicating workers,
explicitly selected as gpt-6-astra with reasoning max; actual canonical IDs
and the manager metadata limitation are in [PROGRESS.md](PROGRESS.md).
The auditor reconstructed decisive matrices and proofs. No physical
operator or state is added and no microscopic simplicity improvement is
claimed. The source family still has eight adjustable magnitudes before
fixing the selector and a severe coefficient hierarchy.

This extends the prior modified
[all-n band](../markerless_all_n_20261118/README.md) and
[uniform local matching](../markerless_uniform_matching_20261118/README.md)
results without modifying their sources. The coordinator owns shared root
summaries; proposed integration text is in [SHARED_SUMMARY.md](SHARED_SUMMARY.md).
