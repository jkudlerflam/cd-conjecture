# Bounds for a direct exchange across the frozen boundary

November 29, 2026. **[Proved, leading free symbol. Independently checked
by the Team C auditor.]** These results distinguish a direct boundary
exchange on its own from combining it with a virtual carrier. They do
not bound all seven-state Hamiltonians.

## A single direct exchange with any on-cell quadratic matrix

Fix a legal equal-length collection of neutral one-head cells. Compress
a literal physical two-site operator to the clock ground vectors on a
boundary. Each end of the left cell is either an `R` data letter carrying
the last bit or its W head. The right cell begins with either an `L`
data letter carrying the first bit or its W head. A matrix element
between two such words fixes whether each boundary site contains its
cell's head, since all other sites of both cells are untouched. If both
payloads change under a charge-preserving two-site operator, the only
possible transition is therefore `R0 L1 ↔ R1 L0`. Diagonal terms can
induce density interactions. The intercell quadratic hopping at direct
first order has only the corner `E_(n−1,0)`. Its nonzero factor and the
Jordan–Wigner sign on arbitrary occupations are derived in the [two-mode
certificate](README.md).

With any Hermitian on-cell one-particle matrix `M`, consider

```
h(k) = M + z t |n−1><0| + conj(z t) |0><n−1|,       z=exp(ik).
```

For any energy `E`, expand `det(h(k)−E)` in its columns. No nonzero
determinant uses either rank-one hopping twice. Hence the Laurent degree
in `z` is at most one in either direction. At a chosen Fermi energy one
can factor out the maximum global power of the spectral parameter due to
identically flat bands. The remaining characteristic coefficient has the
same Laurent bound and is not identically zero in `z`. After multiplication
by `z` it has at most two zeros, counting multiplicity. In particular a
folded one-channel chain cannot create many propagating branches by adding
on-cell orbitals. This only concerns the direct quadratic term. The
virtual two-conversion kernel generally has higher rank.

## Combining a signed corner with a reflection-Gram hopping

Let `J` reverse the `n` logical orbitals and assume the virtual
hopping is `JS` with real symmetric `S>0`. Write `p=ceil(n/2)`,
`m=floor(n/2)`. Suppose the off-diagonal parity block of `S` between
the plus and minus eigenspaces of `J` has rank `m`. Set all explicit
on-cell quadratic fields/swaps to zero. Allow any real corner coefficient,
including one depending on the cell length and all other small scales.
In this normalization

```
T = J Q,       Q = S + β |0><0|,       β real.
```

This form applies to the actual symmetric or antisymmetric real double
conversion when the active path is reflection symmetric. The right filter
is proportional to `F_i^0 ± F_(i+1)^0` and the left filter is its
reflection, with one possible common sign. Their Gram matrix is positive
definite because the right filters have successively distinct lowest
time powers. A remaining overall hopping sign is a shift `k→k+π`.
The saturated off-parity rank follows at each fixed `n` for sufficiently
small active walk relative to mass from the [two-sided clock
proof](../clock/LOW_WALK.md). The one-sided path in the two-mode certificate
has different endpoint filters. The following restriction does not
assume that path is of the displayed reflection-Gram form.

At a Fermi root multiply `h(k)u=0` on the left by `z⁻¹J`.
The result is the real symmetric pencil

```
Q u = ξ D u,       D=J Q J,       ξ=−exp(−2ik).
```

1. If `Q>0`, its pencil against `D>0` has positive real eigenvalues.
   The only one on the unit circle can be `ξ=1`. In the reflection
   parity basis `Q−JQJ` contains only the two off-diagonal blocks.
   They differ from those of `S` by rank at most one. Thus
   `dim ker h(±π/2)≤n mod 2+2`. In fact it equals
   `n−2 rank Q_+−`, and the slopes are nonzero because the derivative
   on the kernel is a direct sum of definite compressions of its two
   parity diagonal blocks with opposite signs. This includes either
   sign of `β` that retains positive definiteness.
2. If `Q` is nonsingular and indefinite, both `Q` and `D` have
   exactly one negative square. An eigenvector of nonreal `ξ` is
   neutral for the Hermitian form `D`. Vectors for any eigenvalues
   in the open upper half-plane are mutually `D`-orthogonal, by
   symmetry of `Q` and `D`. A totally neutral subspace for a
   nonsingular form of negative index one has dimension at most one
   (projection onto the negative subspace is injective). Hence among
   all nonreal unit-circle values there can be at most one conjugate
   pair, each with geometric multiplicity one. This gives at most
   four momenta outside `{0,π,±π/2}`, each with kernel dimension one.
   At `ξ=1` the previous off-block nullity bound still applies. At
   `ξ=−1`, the sum `S+JSJ` is positive and has been changed by
   rank at most two, so `dim ker h(0),dim ker h(π)≤2`.
3. A singular `Q` at the transition between these regimes is positive
   semidefinite with a one-dimensional kernel. A common kernel of
   `Q,D` gives an exactly flat zero mode. It is invariant under
   `J`; remove it and use the orthogonal complement for the pencil.
   Otherwise, at a unit root, `u† Q u=ξ u† D u` with both quadratic
   forms nonnegative. Vanishing of either would place the vector in
   the common kernel. Thus `ξ=1`, with the same parity-block bound.

In particular the number of linear branches is bounded independently
of `n`. Even counting the separate exceptional-angle upper bounds
without optimizing them gives at most `2(n mod 2)+12` linear roots,
with nullities counted. Neither a new arbitrary-length cyclic shift
nor a growing Fermi count can follow in this family by tuning its one
real corner. This statement does not address a complex corner in the
combined pencil, a nonzero on-cell matrix, or other carrier paths.

The nonreal exception can occur in the actual family. The auditor's
four-bit calculation at mass 2, active walk 0.9, balanced ports, and equal
unit rungs uses `β=−1.5/(S⁻¹)_00`. It gives two positive reciprocal
eigenvalues of the pencil and the nonreal unit values
`0.94371256±0.33076669i`, hence four off-axis roots. Its separate exact
two-bit finite check and independent derivation appear in the [audit
records](../audit/). The complete carrier and active-walk hypotheses must
be checked before applying this bound to another parameter slice.
