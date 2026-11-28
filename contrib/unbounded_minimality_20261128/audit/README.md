# Independent audit: mechanism bounds and their escape clauses

2026-11-28. Auditor `/root/independent_audit`, requested model
`gpt-6-astra`, reasoning `max`; parent manager `/root`. The algebra below
was derived independently and then compared with researchers
`/root/restricted_obstructions` and `/root/alternate_routes`. This is
agent cross-checking, not independent human review. The manager owns Git
and IAS operations; this audit launched no cluster job.

**[Proved; independently cross-checked]** The strongest new result here
is the exact rank criterion in [REFLECTION.md](REFLECTION.md). For a
zero-field symbol with hopping `T=J S`, `J=J†=J⁻¹` and `S>0`, the number
of nonchiral free modes is `n−2 rank(B)`, where B is the off-diagonal
block of S in the J-parity decomposition. The often quoted `n mod 2`
conclusion needs maximal rank of B; positivity alone is insufficient.
A uniform field can restore all two modes on an open parameter interval
even when B has maximal rank. This refutes a proposed algebraic no-go,
not the actual seven-state calculation or the need to realize the Gram
matrix microscopically.

[FREE_RANGE.md](FREE_RANGE.md) independently verifies the sharp bound
`c≤qR` for an exactly quadratic q-orbital range-R fermion chain with
ordinary linear zero crossings. Its counting includes pairing, tilt,
and coincident zero momenta. A literal three-term qubit Hamiltonian
checks the tilted BdG normalization.

[OTHER_VERDICTS.md](OTHER_VERDICTS.md) checks rank-one separators,
literal blocking costs, d=1, and compactness/velocity arguments. These
are restricted statements; none establishes a general lower bound d≥9
or an unbounded-c construction below nine states.

Run `python3 contrib/unbounded_minimality_20261128/audit/exact_checks.py`
from the repository root to reproduce the small exact-arithmetic checks
and write [checks.json](checks.json). Only Python's standard library is
used. No many-body size extrapolation is performed. Sources actually
opened are recorded in [SOURCE_LEDGER.md](SOURCE_LEDGER.md).
