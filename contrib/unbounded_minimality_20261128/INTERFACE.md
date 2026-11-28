# Team B interface

2026-11-28. **First substantive results independently derived by the dedicated
auditor and exchanged with both researchers.** Full proof/check files are being
assembled. These are restricted theorems and counterexamples, not a new CFT
claim for the seven-, eight- or nine-state microscopic models.

## Decisive correction for Team A: reflection alone is insufficient

Let `J=J*=J^-1` be flavour reflection and `S>0`. In the J-parity basis write
`S=[[A,B],[B*,C]]`. For the zero-onsite symbol

```
h0(k) = J S exp(ik) + S J exp(-ik),
```

the only possible zeros are at `k=±pi/2`. Their number of linear eigenbranches
at each point is exactly `m=n-2 rank(B)`, hence the free total `c=m`. The count
`n mod 2` requires **maximal cross-parity rank**, an extra hypothesis about S.
Proof: off those points use the Schur complement of `2 cos(k) A`; at the two
points the off-diagonal block has rank `2 rank(B)`, and the derivative is
definite separately on the two kernel blocks. Researcher 1 and the auditor
derived this independently.

Even full cross-parity rank does not obstruct four roots after a scalar field:

```
J = [[0,1],[1,0]],  S = [[2,1],[1,1]] > 0,
T = J S = [[1,1],[2,1]],  h(k)=f I+T exp(ik)+T^T exp(-ik).
det h = f^2-1 + 4 f cos(k) - 4 cos(k)^2.
```

For **every `1/sqrt(2)<f<1`** the roots
`cos(k)=(f±sqrt(2f^2-1))/2` are distinct and strictly between zero and one.
All four Fermi points are simple and the exact free symbol has c=2.
At `f=4/5`, their cosines are approximately 0.135425 and 0.664575. Here
`[S,J] != 0`, so this is not the commuting fine-tuned example. The open
four-root condition survives sufficiently small coefficient perturbations.
Researcher 2 supplied this strengthened example; the auditor independently
verified it. **Realizability by the actual seven-state carrier is unproved.**
Its role is to refute a `T=JS, S>0`-only obstruction, not the repository's
explicitly limited numerical failure at its tested points.

## Other reusable checked restrictions

- **Microscopic quadratic bound:** `c <= q R` for exactly quadratic q-complex-
  orbital range-R TI chains with nonzero BdG determinant and only isolated
  linear zeros. The `2q`-dimensional Laurent symbol has at most `4qR` zero
  multiplicities; Nambu counting gives c equal to one quarter that count.
  Includes pairing and tilt. It does not apply with q equal to an unbounded
  number of effective cell payload modes.
- **Exact contiguous blocking cost:** the translated A-site cluster Pauli
  strings can all fit in at most two uniform blocks only if `b>=A-1` qubits
  per block. Thus the blocked physical dimension is `2^b>=2^(A-1)`.
  Pauli orthogonality prevents a string on three blocks being represented
  as a sum of adjacent two-block operators. This excludes only that exact
  conversion, not arbitrary encodings or interacting emergent constructions.
- **Rank-one separator:** a fixed conserved rank-one onsite-marker pattern
  with bounded gaps compresses NN H to independent finite intervals. Any
  interval degeneracies are static; they do not furnish propagating CFT modes.
  No claim is made about arbitrary entanglement in a degenerate ground space
  or the marker-free sector. Contextual/rank>1/mobile markers evade the premise.
- **No uniform velocity floor even for simple qubit bonds:**
  `H_mu=-(1/2)sum(XX+YY)-(mu/2)sum Z`, `|mu|<2`, has `c=1` and
  `v=2 sqrt(1-mu^2/4)`. Under coefficient-norm normalization by
  `sqrt(1/2+mu^2/4)`, v still tends to zero as mu tends to 2 from below,
  while the nonzero coefficient spread tends to just 2. The endpoint is
  quadratic/nonconformal. This is not an unbounded-c example.

## Cross-audit in progress

Read Team A's eight-state single-express bond and seven-state background-control
seed. The latter's `exact_seed7.py` is now assigned to our researchers for
independent clock-profile, root-algebra and microscopic-controllability checks.
A successful n=2 seed must remain distinct from an arbitrary-n family and
from interacting ground-sector/CFT matching. The d8 model's lost species
symmetry must be retained in the onsite self-energy and port amplitudes.

## Inputs for coordinator

All three requested `gpt-6-astra` / `max` workers actually launched; actual
identifiers and first independent-audit assignment are in PROGRESS.md.
No Team B cluster job is running. The [primary cluster paper](https://arxiv.org/html/1504.07044v3)
has growing interaction support and parity-correlated boundary sectors in its
duality. No literature-wide minimal-d claim is made.
