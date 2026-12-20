# Retaining the qutrit spin operator at fixed rotation radius

**[Proved.]** Use the [order hypotheses](ORDER.md) with
$K=x^{-12}, z=x^{-64}$. Allow **any**
$x\le g\le g_0$ for sufficiently small fixed $g_0$.
It can be held fixed or vary with the ring and with $x$.
Set
$$
 b=n+7,\qquad L=bJ,\qquad \omega=x^8,\qquad
 \Delta=\omega g^4,\qquad \xi=x g .
$$
All constants can depend on $n,\eta,\nu$.
For the rank conclusions use $\eta$ as in the
[band proof](BAND.md).

Let $R_g$ be the negative pair return from the two recorded
unit sources on perfect neighbouring tapes with the full
contact costs of [the mobile calculation](LOW.md#the-mobile-trajectories).
In particular use $g(-4I+X)$ at the far left and $g(I+Y)$
at the far right. Take $c_g$ its normalized trace. By
[exact quadratic closure](../two_rail_turn_20261219/EXACT.md),
$$
 R_g=c_g I+g^4\sum_{ij}T_{ij}(g)\alpha_i\otimes iP\alpha_j,
 \qquad T(g)=-8T+O_n(g),\qquad c_g=-2F_n+O_n(g),
$$
using (6) for $T$. This includes the scalar effects of the
linear endpoint shifts. Let $X_g$ be the periodic spin chain
with the displayed intercell term divided by $g^4$ after
subtracting its scalar, and with (6)'s internal beta term.
Write $a_g=\omega(\nu+c_g)$.

## Blocks and estimates

Record all C positions and the values of bits within two
sites immediately before or after each triple CCC. Record
only these letters. The orthogonal blocks leave the other
bits free. A good cell is a complete marker $00CCC11$
followed by $n$ bits and then the beginning of another
complete marker. It includes the first marker and those
$n$ bits. Its payload is unrecorded. Such cells are
disjoint and their positions are fixed in each block.
Let $m_{\rm bad}$ count sites outside good cells, and
$X_g^{\rm cut}$ retain all internal terms on good cells
and intercell terms joining consecutive good cells,
including across the cyclic seam.

A bounded-depth, bounded-range circuit gives an exact
conjugate with the unrestricted operator inequality
$$
 \widetilde H\ \ge\ J a_g+\Delta X_g^{\rm cut}
                      +c\omega m_{\rm bad}-C\omega\xi L.          \tag{8}
$$
On the sum of perfect blocks its compression differs
from $b$ copies of $J a_g+\Delta X_g$ in norm by at
most $C\omega\xi L$. These estimates hold above a
constant length threshold. The order theorem also holds
throughout this larger parameter range with error $C g$
and constant length threshold.

## Sharper mobile error

The [high reduction](HIGH.md) still applies since
$\delta\ge 2x^{13}$ and $g$ is bounded. At the
$P_*$ level the three kinds of $V$ emissions have a
useful separation.

* The $\sqrt{15g}$ emission in a clean word leaves
  at least four consecutive C's.
* The other two create **no** run of four on such
  an input. The $x$ move changes $00CCC$ to $C1CCC$.
  The preceding letter cannot be C by the six-site
  exclusion. The $B$ move replaces $sCCsC$ by
  $1CCCr$ and hence isolates a run of exactly three.
  Its inverse cannot fire on a clean word. After
  projecting by $R$, every surviving output of
  these two emissions contains $C u CCC$ for some
  bit $u$. For the $B$ move this follows because
  an exterior bit before $1CCC$ would trigger $M$.

All high operators preserve C positions. Consequently
the two classes have zero cross return. The inverse on
the second class is bounded by one because of the
$N_{CuCCC}$ sum, and that return is $O(x^2)$ in local
absolute norms. On the first class the inverse is bounded
by two, and the $x$-dependent change is $O(x)$ by the
resolvent identity. Thus the active-column discrepancy
in the [order proof](ORDER.md#rotation-for-the-mobile-heads)
is $O(xg+x^2)=O(\xi)$ at fixed rotation radius.
The exact cancellation on neutral columns still uses
the full inverse at $x>0$. In particular there is no
uncancelled $x^2$ term on those columns.

## Fixing the radius

Use the [matched-pair choice](../small_marker_order_20261219/FIXED.md)
in the mobile rotation. For adjacent lengths $n,n$
replace the truncated series by $K_i(g)^{-1}$ on the
two tapes. For every other pair use the truncation
at a large fixed $r>n+1$. The inverse has uniformly
bounded absolute norm by the same geometric estimate.
The exact case uses a bounded interval, retains the
dimer location and record, and commutes with all
individual high tests on its support as before.

At a mismatched source the truncation leaves a neutral
to medium entry of size $P(r)x^4 q^r$ and a neutral
return error $P(r)\omega q^r$. Both have a spacing
witness at the neutral end within fixed distance.
For a long incoming gap the last site before the
current marker is already beyond the first $n$ sites.
For a short incoming gap its starting marker is in
range. Outgoing errors are witnessed at the start or
the first excess site. Use a fraction of the medium
margin on the open entry. The total opposite and
neutral payments are at most $P(r)\omega(q^{2r}+q^r)$
per spacing witness, with incidences included. Fix
$r$ large enough that this uses less than one quarter
of the positive spacing margin. The other mobile errors
in the neutral return are now $O_r(\omega\xi)$, and
squaring the remaining one-ended size $O_r(x^4\xi+x^8)$
costs less. The unconditional high errors $O_r(x^{10})$
are also within $O_r(\omega\xi)$ since $g\ge x$.
For order one can pay all mixing changes at local
cost $O_r(\omega g)$. Thus the local order criterion
has constant radii and the claimed error.

For (8) retain the whole mixing change at good junctions.
The positive high, medium and spacing tests control
$c\omega m_{\rm bad}$ because an uncovered site has
a witness within fixed distance. Missing junctions and
missing beta edges number at most a constant times
$m_{\rm bad}$ on each configuration. Their mixing
changes and the replacement of local scalar counts by
the common $J a_g$ cost $O_r(\omega g)$ per missing
site. Choose $g_0$ small to absorb this. On a good pair
with an interfering high or medium defect in its buffer,
extending the perfect interaction costs $O_r(\omega)$
at an entry with such a witness on at least one end.
A fraction of the strong margin pays this with opposite
cost $O_r(\omega^2)$. This is the
[good-run accounting](../small_marker_order_20261219/COMPARISON.md#proof)
with linear mixing changes. On perfect blocks no omitted
junction or truncation term remains, proving both sides
there. Local terms cannot join distinct perfect origins
above a constant length threshold. This proves (8)
and the compression claim.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
