# Uniform high-penalty comparison for the qutrit bond

**[Proved.]** Use [(1)](README.md#literal-interaction) on
arbitrarily long rings with
$$
       g=x^{1/8},\qquad K=x^{-12},\qquad z=x^{-64}.
$$
We give a local version of [the ordered high limits](LOW.md).
The choices of powers here are sufficient. No optimality is intended.
All local estimates use the larger of the absolute row and column
sums at a center. Constants may depend on $n,\eta,\nu$, with
$x>0$ sufficiently small. This proof uses fixed radii independent
of $x,L$.

## Statement

After a change of bit bases controlled by C positions and two
local circuits, the exact Hamiltonian has the following form.

1. On locally $P_*$ input and output, its bounded interaction
   is exactly the compression in (2) of [the reduction](LOW.md),
   after the $Km$ cancellation, including the $g(I+Y)$ price
   and with the $R Q R$ inverse evaluated at the actual $x,g$.
   Occurrences of the local terms can be matched separately,
   including the diagonal per marker. Errors of local size
   $O(x^{10})$ are allowed throughout.
2. The other terms have local positive lower bounds paying
   a fixed fraction of the following diagonal costs, up to
   $O(x^{10})$ locally. Their entrywise absolute forms on
   nonnegative vectors are bounded by a constant times nearby
   costs plus the same error. In the new basis the costs are
   the local summands of
   $$
   Z=z^6D+z^4M+
     z^2\left(N_{CCCC}+\sum_b N_{CbCCC}+xQ_0\right)
                                  +K N_{C00CCC}.                  \tag{7}
   $$
   They vanish precisely on $P_*$. The large terms and
   the assignments of their payments can be transported
   through further near-identity rotations preserving every
   one of these individual diagonal tests.
3. The initial basis change is identity on $P$ and preserves
   every C indicator. The remaining gates differ from identity
   by $O(x^{10})$ each. The circuits use a bounded number
   of colours with the extension property of the
   [local cost criterion](../small_marker_order_20261219/ORDER.md).

## Basis and local inversion

Rotate the middle bit of each $C b CCC$ to diagonalize $P_+$.
The controls are C positions, invariant under all these gates,
so the gates commute. $M$ is unchanged, as are all C positions,
the individual five-C tests and the indicator of any guard
failure **somewhere**. In particular $P$ is unchanged.
Use this basis until undoing all the circuits. A clean
interval for $P$ or $P_*$ can be completed by data after
trimming a fixed buffer. Retain full runs and their forced
neighbours in the interior. Distinct trimers require at
least four intervening letters, with two bits on each
side. At an end continue with required guard bits and
enough further bits to clear all tests. The same property
holds for neutral tiles.

Here and below the symbol $Q_0$ in (7) is a diagonal test
in the **new** coordinates. In these coordinates the
operator $Q$ has local lower and entrywise upper bounds by
constant multiples of the parentheses in (7). For the
lower bound, split each $W_j$ together with the corresponding
failed guard projection. Each such block retains at least
half the original $x$ payment, and $CCCC X/2$ leaves
at least half of $N_{CCCC}$. The controlled rotation changes
a guard matrix only in the presence of a nearby $C b CCC$.
That cost, unchanged under rotation, can pay $O(x)$ for
every such incidence while retaining a fixed fraction.
The same split gives the absolute upper bound, since the
changed entries are supported on those patterns at both
ends and the remaining failed tests have size $O(x)$.
All these allocations are local, with bounded multiplicity.

For a $V$ emission from a clean neighbourhood, inversion
of $R Q R$ on its image in $R$ is local. All these high
operators preserve the set of C positions. At fixed positions
each triple CCC acts only on bits within its two exterior
letters on each side, including the constraints in $D,M$.
Two such bit neighbourhoods are disjoint for distinct
unchanged trimers. After a single emission, join overlapping
neighbourhoods, retaining the ones touched by the emission
and their entire connected components. Their union has
bounded diameter. Indeed any new triple meets the five-site
change and an unchanged triple can adjoin this set but cannot
continue through another unchanged triple. A change only
of exterior bits requires including the affected old triples
as well. All other terms annihilate the unchanged clean state
and do not act on the retained bits. There is a failed test
on every output of the emission. Inversion on the positive
part of this bounded matrix therefore suffices, with norm
$O(1/x)$ also in absolute sums by the fixed dimension.
Here $P$ is the zero space, and the projection onto $R$
preserves orthogonality to it. In particular this argument
does not require an inverse on an interval whose length
grows with the ring.

## Two rotations

Use the [symmetric colour products](../small_marker_order_20261219/ROTATIONS.md)
with action by commutator $[S,H]$. At fixed radius a
generator of local norm $\sigma=o(1)$ leaves a tail of
size $O(\sigma^{j+1})$ times the input local norm after
degree $j$. This follows by expanding the exponentials in
the bounded gate cone. All remainders are kept in the
conjugated Hamiltonian.

First retain in $z^3\sqrt K\,U$ the edges with a locally
$P$ endpoint, together with their adjoints. Use a fixed
clean buffer covering all affected tests and the above
completion. Divide the outgoing entries by the local
increase in $z^6 D+z^4 M$ and take the negative adjoint
on reverse edges. This is at least $z^6$ in the denominator
because the other endpoint has a five-C run. The first
commutator cancels the retained edges. Generator sizes are
$O(\sqrt K/z^3)$. The second commutator on the diagonal
penalty together with the first on the retained edges
gives half the commutator with those edges. On locally
$P$ endpoints it is precisely the negative $U$ return
of (2), up to $O(K/z^2)$ for omitting the $z^4 M$
part of the denominator. In this return the $D$ inverse
has norm at most one. The commutator with the discarded
$U$ edges is $O(K)$ with no clean-to-clean entry.
The tails cost $O(K^{3/2}/z^3+\sqrt K/z)$, including
the first commutator with $z^2 Q$.

Next use the generator $z^{-1}(A-A^\dagger)$ with
outgoing columns
$$
                        A=(R Q R)^+R V P .
$$
This formula is implemented on each emission with its
clean input buffer as above, using only the local inverse.
It changes no individual $D,M$ tests, since each is zero
at both ends on the affected neighbourhood. Its local
norm after the $z^{-1}$ is $O(1/(xz))$. The first
commutator with $z^2Q$ cancels the $zV$ edges out of
locally clean words within $R$. A residual from that
commutator to the complement of $R$ is allowed. On clean
input and output the degree-two calculation gives
$-V R(R Q R)^+ R V$. In fact the first commutator with
$zV$ contributes the two negative products and the
second with the penalty restores $A^\dagger Q A$.
The generator preserves the first two penalties exactly.
The higher tails on $z^2Q,zV$ and changes to the terms
of size $O(K)$ cost
$O(1/(x^3z)+K/(xz))$ locally. The discarded $U$ terms
are accounted for separately below.

These clean-endpoint identities can be read per local
source. For off-diagonal entries combine overlapping
contributions at the first changed site of a lifted
short interval. Diagonal products use the initiating
emission as anchor, summing the finitely many possible
returns. Clean buffered completions then give exactly
the matrix calculations in (2). The products cannot
remove a failed test from a disjoint distant source.
No global norm bound is used to infer a local cancellation.

## Local payments

We give the remaining estimates to verify that (7) suffices.
Use the [two-endpoint rule](../small_marker_order_20261219/COSTS.md#accounting-for-all-other-entries).
For a block of absolute row and column bound $\rho$ with a
witness of size $p$ at one end, a small fraction of the
witness suffices together with $O(\rho^2/p)$ at the other
end. Use the first witness near the anchor on each affected
configuration. There are boundedly many incidences here.
The payments control both the lower form and the upper
entrywise absolute form. They are assigned by adding and
subtracting the actual diagonal payments locally.

* Each discarded $U$ edge costs $O(z^3\sqrt K)$, has
  a five-C witness at one end and a failed guard test at
  the other. The latter payment $O(K)$ fits in $xz^2$.
  Conjugation by the second circuit changes these terms
  by at most $O(z^2\sqrt K/x)$ with a five-C endpoint
  still present because the circuit preserves the test.
  Its opposite payment $O(K/(x^2z^2))$ fits the error.
* At degree one of the second rotation, including the
  original $zV$, a residual of size $O(z/x)$ with a
  clean endpoint requires a nonzero $D$ or $M$ test at
  the other end. The least such cost is at least $z^4$
  for small $x$, since $z^2\delta\ge1$. The opposite
  payment is $O(1/(x^2 z^2))$. If both ends have
  guard failures, $xz^2$ covers both.
* All unassigned terms up to degree two with a failed
  guard at one end have size at most $O(K+x^{-2})$,
  giving an opposite payment $O(K^2/(xz^2))$.
  This includes the extension of the bounded return
  formulas away from clean neighbourhoods.
* On $P$ the $V$ return has bounded local norm, even
  as $x$ decreases. The $\sqrt{15g}$ move always
  produces at least four C's in a row, so its inverse
  has norm at most two on those positions. All other
  endpoints have size $O(x)$ and use at worst $O(1/x)$
  in the inverse. The $U$ return and $K m$ leave
  $K k/(1+k)$ plus $O(g)$ at each trimer, in the
  notation of [the guard calculation](LOW.md#a-six-site-exclusion-from-five-sites).
  Indeed on the image $D$ is $1+k$ plus a bounded
  number of terms of size $\delta$. The divergent
  diagonal is comparable with $K N_{C00CCC}$ on $P$.
  Use that latter indicator to extend the cost
  locally to arbitrary words, charging discrepancies
  near failed tests as in the previous item. The
  remaining bounded entries with just one such
  six-site witness cost $O(1/K)$ at the other end.

Every stated error is $O(x^{10})$ or smaller. This argument
gives a local interaction with individual lower margins, as
in the bookkeeping of the cited rule. In transporting it through
a further circuit commuting with the individual costs, conjugate
each paid block together with its diagonal funding. The lower
inequality is preserved. For the absolute upper bound apply
the entrywise absolute circuit to the nonnegative test vector
on that block's cone. The entrywise matrices preserve every
diagonal test sector and have product norm at most
$\exp(\sum_{\rm cone}\|S_i\|_{\rm abs})$ for the new circuit
generators. This is bounded when polynomially many small
gates meet each cone with bounded total norm. Incidences and
supports may then grow polynomially in the cone radius.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
