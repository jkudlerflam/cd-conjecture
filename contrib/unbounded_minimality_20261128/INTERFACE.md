# Team B interface

2026-11-28. First checkpoint pushed as `19335b93`. **Results independently derived by the dedicated
auditor and exchanged with both researchers.** Proofs and independent checks
are saved below. These are restricted theorems and counterexamples, not a new CFT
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

## Team A finite d7 seed independently reproduced

The dedicated auditor reconstructed the n=2 scalar carrier resolvent using
the degree-five Cayley-Hamilton polynomial of the nine-dimensional Kronecker
sum, independently of Team A's inverse. All four rational T entries match
exactly. With the physical imaginary-swap perturbation giving logical
`delta=1/10000`, its own four tangent-root boxes and rational complex
rectangles prove all ten unordered pair products distinct with chord margin
**greater than 1/5**. Researcher 2 independently rebuilt the scalar inverse,
the complete four-payload-state control projections and all 1,078 local
transition contexts; a separate interval calculation gives margin **greater
than 1/4**. See [auditor raw check](audit/team_a_exact.json) and
[researcher raw check](alternatives/seven_state_checks.json).

The claim is a **finite n=2 leading-band certificate in the seven-state
architecture**, not a microscopic c=2 theorem or an arbitrary-n family.
We have not independently reproduced Team A's full-Fock quartic RG calculation.
Its reciprocal and chiral seeds must remain separate. Nonzero-port sector
selection, interacting volume-uniform matching and dressed infrared control
remain necessary. The d8 model's lost species symmetry must also be retained
in its onsite self-energy and port amplitudes; no d9 theorem transfers to it.

## General-n background controls and the n3 discriminator

Fix the vacuum clock and the carrier/port rules. Write `p_j=|v_j|^2` for
clock positions `j=0,...,n`, with logical bits `i=0,...,n-1`. The **actual**
first-order projections of the added data fields and background swaps are

```
gamma_i = sum_(j>i) p_j,
ell_i   = sum_(j>=i+2) p_j,   r_i = sum_(j<=i) p_j,
M_ii = mu + eta gamma_i,
M_(i,i+1) = kappa_L ell_i + kappa_R r_i,
M_(i+1,i) = conjugate(M_(i,i+1)),
M_ij = 0 for |i-j|>1.
```

Here `mu,eta` are real and `kappa_L,kappa_R` may be complex; their phases
are physical swap controls. For matched swaps `kappa_L=kappa_R=kappa`,
the visibility is `b_i=1-p_(i+1)`. The microscopic coefficients must be
the displayed logical numbers times the actual weak energy scale;
for the n=2 seed this is `W=lambda^2 g^2/16`. Using unscaled coefficients
changes the clock/carrier whose T was certified.

At n=2 the profiles are `gamma=(3/4,1/4)` and `b=1/2`, giving all four
real directions of a Hermitian 2-by-2 M. At n=3 with the unbiased clock,

```
p0=p3=(5-sqrt(5))/20,  p1=p2=(5+sqrt(5))/20,
gamma=( (15+sqrt(5))/20, 1/2, (5-sqrt(5))/20 ),
ell=(1/2,(5-sqrt(5))/20),  r=((5-sqrt(5))/20,1/2),
b0=b1=(15-sqrt(5))/20.
```

The matched family is `I` plus the three spin-one generators (four real
controls). Independent complex LL/RR swaps yield arbitrary two adjacent
off-diagonals, but still only two diagonal directions: six real controls,
with no 0-to-2 matrix element. This describes the **fixed carrier's added
background controls**, not every possible parameter change of a seven-state
bond. Neither dimension count is a six-root obstruction.

## n3 discriminator resolved positively, at leading order

Team A supplied a six-root point in the **independent complex LL/RR** family:

```
M = 10^(-6) [[-25212, -22573+2i, 0],
            [-22573-2i, -33668, 12062+4i],
            [0, 12062-4i, -42124]].
```

Our auditor independently reconstructs the path-four scalar T using its
degree-nine annihilating polynomial, verifies the exact rational sextic,
and certifies six simple roots and **all 21 unordered pair sums distinct,
with chord separation greater than 1/40**. The actual physical control map
was separately verified in the quadratic field `Q(sqrt(5))`. This point
is outside the matched-swap subfamily, since `M01 != M12`, but introduces
no new physical state or swap monomial. See
[independent n3 audit](audit/TEAM_A_N3_AUDIT.md),
[certificate](audit/n3_candidate_audit.json) and
[exact physical/CAR checks](alternatives/n3_controls.json).

The manager, researcher 2 and auditor also independently derived the missing
**all-n formal leading onsite cancellation** for this specific real-carrier,
equal-port-magnitude family. Gauge A-head words by the parity of bits to their
left. The source becomes `|BA> I-|AB> P_L`. Two same-cell conversions have
a real symmetric coefficient K and sum to
`sum K_ij (f_j f_i^dagger+f_j^dagger f_i)=Tr(K) I`.
Cross-cell terms give the verified `T=-2 U^T R V`; background controls enter
through their direct code projection at this order. This closes an omitted
onsite-term issue at formal `lambda^2 g^2`, not at higher orders or in
the interacting thermodynamic theory.

The leading branch-speed certificate is greater than `10^(-7)` in normalized
cell-momentum units. Original-site physical speeds multiply this by `4W`,
where `W=lambda^2 g^2 (3-sqrt(5))/40`. Team A's direct numerical minimum is
about `1.21e-6` in the same normalized units; the audited lower bound is
conservative. Weak complex-transition magnitudes have spread about 2.55,
while real/imaginary Hermitian quadratures have spread about `2.90e4`.
The full coefficient spread also includes g, lambda and W. This is a useful
finite-member compression, with substantial tuning still visible.
At K=0 there are 27 literal monomials in the stated complex matrix-unit
basis, or 18 nonzero real-Hermitian components. Six real background controls
must not be confused with either count. An independently checked sufficient
quadratic-symbol perturbation ball has radius `9.61e-12` in normalized
energy units; this is a conservative guarantee, not a necessary precision
or an interacting stability radius.

Our one bounded 4,000-point symbol probe found at most four roots; Team A's
exact six-root certificate demonstrates why that failed probe is not a no-go.
The independent controls allow the actual n3 counterexample, so the reduced
control-space dimension is not an n3 exclusion.

**Next unresolved discriminator:** an arbitrary-n six-control band family
for the actual carrier matrices and clock profiles, followed by higher-order
interacting and sector-selection matching. The n=2 and n=3 certificates are
two finite members. They do not establish unbounded c, a new microscopic c,
or a literature-wide smallest-d construction.

## Inputs for coordinator

All three requested `gpt-6-astra` / `max` workers actually launched; actual
identifiers and first independent-audit assignment are in PROGRESS.md.
No Team B cluster job is running. The [primary cluster paper](https://arxiv.org/html/1504.07044v3)
has growing interaction support and parity-correlated boundary sectors in its
duality. No literature-wide minimal-d claim is made.

All workers have now completed this checkpoint. No Team B numerical job or
unattended scan remains. The final publication includes the successful n3
cross-audit and the failed probe's exact scope.
