# Literal modified d=9 numerical validation

2026-11-28. **[Independently audited finite-cluster numerics; no new CFT theorem.]** Team D
of the fixed-dimension campaign. The target is the modified physical
nine-state, Hermitian, one-site translation-invariant nearest-neighbour
family. Coefficients are fixed before physical chain length grows.

The IAS baseline passed, and a new n=2 full-Fock finite-coupling comparison
has been independently reproduced from literal local rules. See
[RESULTS.md](RESULTS.md) for spectra, convergence, a two-cell winding
correction and a same-length wrong-sector comparison. Exact invariant-sector results, finite-order
effective Hamiltonians and free band calculations are labelled separately.
No microscopic unitary compact Virasoro central charge is inferred from
a finite list of levels or logical modes.

## Team and checks

The requested configuration is GPT-6 Astra, reasoning Max for the manager
and three communicating workers. Worker spawn calls explicitly used
`gpt-6-astra`, `max`, `fork_turns=none`; returned canonical IDs are recorded
in [PROGRESS.md](PROGRESS.md). The manager's actual model setting is not
exposed by a runtime introspection tool in this chat and is not independently
verified here. No model substitution was requested. Agent auditing is not
independent human review.

- [CLAIMS.md](CLAIMS.md): assumptions, status and audit.
- [RUNS.md](RUNS.md): IAS source snapshots, resources and observed results.
- [INTERFACE.md](INTERFACE.md): information for Team C and the coordinator.
- [SHARED_SUMMARY.md](SHARED_SUMMARY.md): proposed coordinator text.

Only this directory is owned by Team D. The coordinator owns shared root
summaries. Previous sources are
[modified all-n](../markerless_all_n_20261118/README.md),
[uniform matching](../markerless_uniform_matching_20261118/README.md), and
[original 9/10](../markerless_d9_d10/README.md), the last for comparison
without transfer of hypotheses.
