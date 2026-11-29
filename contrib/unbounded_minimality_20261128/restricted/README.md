# Restricted quadratic bounds and the reflection loophole

2026-11-28. Author: Team B researcher 1,
`/root/restricted_obstructions`, configured by the manager as
`gpt-6-astra`, reasoning `max`. Independent agent checks by
`/root/independent_audit`; the robust noncommuting reflection example was
provided by `/root/alternate_routes` and independently verified here.
No human review is claimed.

**[Proved; independently checked by an agent.]** An exactly quadratic,
one-site translation-invariant chain with `q` physical complex fermion
orbitals per site and microscopic hopping/pairing range `R` has total
nonchiral Virasoro charge `c <= q R`, provided its complete gapless theory
consists of ordinary linear free-fermion branches. Pairing, tilt,
asymmetric Fermi points, and coincident linear crossings are included.
This is a bound on a specified microscopic free class, not on every
Hamiltonian of on-site dimension `d`. See [PROOF.md](PROOF.md).

**[Proved; independently checked by agents.]** Reflection times a
positive Gram matrix does not imply a small central charge. Even a
noncommuting two-orbital example has four simple Fermi points throughout
an open uniform-field interval. The exact zero-field count instead
depends on the rank of the Gram matrix between the two reflection
parities. See [REFLECTION.md](REFLECTION.md). This refutes an overbroad
inference from a structural slogan; it does not realize that matrix in
the existing seven-state physical carrier.

The microscopic `d=1` obstruction is exact: the many-body Hilbert space
is one-dimensional, every Hamiltonian is scalar, and there is no
nontrivial bulk CFT or positive `c`. No conclusion `d >= 9` follows from
these results. Compactness and velocity-weighted inequalities need
additional dynamical hypotheses, stated in [PROOF.md](PROOF.md).

Run the small checks from the repository root:

```sh
python3 contrib/unbounded_minimality_20261128/restricted/checks.py
```

The script uses only the Python standard library. It verifies exact
Laurent coefficients, Nambu branch multiplicities at an Ising cone,
tilted paired crossings, sharp `q R` examples, and the reflection
counterexample. It writes [checks.json](checks.json); these finite checks
support the proofs and are not substitutes for them. No cluster job or
many-body scan is needed. Sources and inherited qualifications are listed
in [SOURCE_LEDGER.md](SOURCE_LEDGER.md).
