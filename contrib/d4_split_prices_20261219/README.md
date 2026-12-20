# Unequal single-carrier prices and two-sided emission at four states

## Claim

**[Proved.]** Three one-site-invariant Hermitian nearest-neighbour
chains with four physical letters use long A runs and guarded
release. In their successive fixed-ring high limits, suppose
the all-bit layout and the desired marker have equal zero
energy, all competing open lengths have nonnegative prices,
and both single-carrier species have common price $m>0$.
There is an obstruction to using a very expensive **single**
release followed by a low-energy pair on opposite tapes.
For any target $k\ge4$ and $1\le j\le k-2$ the bare cost
of a shortened marker and $j$ free carriers obeys
$$
     jm\ \le\ f(k-j)+jm\ \le\ \tfrac32 jm.                     \tag{1}
$$
In particular, the single cannot become expensive relative
to the pair by changing run prices. This is a comparison
of diagonal energies, before adding the walks. If the
hopping and read norm per carrier is below $(1-c)m$ with
fixed $c>0$, the pair on two tapes still costs at least
$2cm$ and the single has energy at most $5m/2$ in the
sectors with conserved markers and one head per tape.
Tuning a kinetic band to threshold is a different possibility.

[Unequal prices](SPLIT.md) admit a different reduction.
This work concerns the mechanism of the
[five-state correlated launch](../d5_recorded_20261219/SOURCE.md)
at smaller microscopic dimension. It gives no Virasoro charge
or new fixed-coupling CFT.

## The run inequality

Use the guarded spaces, run terms and hypotheses of any of

* [the two successive guard limits](../d4_long_marker_20261219/GUARDS.md),
* [the tied guard](../d4_long_marker_20261219/TIED.md),
* [the coherent guard at zero contacts](../d4_long_marker_20261219/COHERENT.md).

Allow arbitrary linear diagonal terms in $N_C,N_{AA}$ and
a common positive rescaling of the remaining square.
Do not include slow data or good-guard emissions in this
test. For open runs write
$$
 f(i)=m+(i-1)q+s_i,\qquad s_2=s_3=0,\quad
           s_{i+j-1}\ge s_i+s_j\quad(i,j\ge2).                \tag{2}
$$
In particular $s_i$ is nonnegative and nondecreasing.
Here $s_i$ denotes the minimized sum of residual squares
before the extra diagonal prices. We verify the stronger
last inequality to make the boundary convention precise.

In the two successive limits, only the first $i-2$ edges
of a run of length $i$ keep their square after freeing
the final bond. Dropping one intervening edge splits the
remaining $i+j-3$ edges on a run of length $i+j-1$ into
segments of $i-2,j-2$ edges. Each segment is bounded
below by its independent minimum over the one-B variables.
The empty and single-edge cases have zero minimum.

In the tied version use
$s_i=1/4+2(i-4)/7$ at $i\ge4$ in the units of (32).
With both indices at least four, subtracting the two
values gives $6/7-1/4>0$. Otherwise use monotonicity.

For the coherent guard the single-B edge form on $i-1$
edges has the additional free adjustment of the BA target
by one alternating sequence. This is [equation (18)](../d4_long_marker_20261219/COHERENT.md#end-to-end-coefficient):
the BA target at the first edge is immaterial in the
difference constraints, and on the remaining edges the
adjustable vector has alternating signs. On a run of
length $i+j-1$ split all edges into $i-1$ and $j-1$.
The restriction of an alternating sequence is still an
alternating sequence with possible change of overall sign.
Freeing its coefficient separately in each part, and also
duplicating the shared end variable, only decreases the
minimum. With at most two edges the alternating freedom
removes the only possible mismatch. This proves (2).

Since $f(3)\ge0$, $q\ge-m/2$. Subtract $f(k)=0$
from $f(k-j)$ and apply (2) to get
$0\le f(k-j)\le-jq\le jm/2$. Adding the single costs
gives (1). In particular a diagonal separation with
$k\to k-1\to k-2$ as in a proposed direct two-end
release cannot use an arbitrarily large ratio of the
first excited price to the paired price. If instead
each step removes two A's while producing one carrier,
the same proof gives $m+f(k-2)\le2m$, still no such
separation when the remaining lengths are at least two.

## Provenance

Codex GPT-6, 2026-12-19. Analytic proof using the three
linked high reductions. No external inputs, computation
or independent review for (1). The claim is restricted
to these run terms and does not rule out four-state
correlated emissions.

[The spacing proof](SPACING.md) selects every prescribed
positive tape length with the scalar walkers. The single-marker
competitor has a triangular walk domain.

[Two signed walks and opposite spin axes](READ.md) preserve
the spacing conclusion for small fields. They give a
[noncommuting chain](RANK.md) of selected cells with
operator Schmidt rank $2^n-1$ across a junction modulo fields,
for every length and generic angle at fourth order.

A separate [two-spin gate](GATE.md) uses the costly A
singleton to pass a spin operation through each tape.
The same physical four letters select all positive lengths
again, with a modified endpoint price.

[Both terminal directions](CLIFFORD.md) implement compatible
Clifford reads in that variant. The complete junction includes
one-cell fields already at linear order.

The [Clifford transfer](CROSS.md) has full rank $n$ for
generic carrier price and sufficiently weak read. At high
price even removing both fields leaves no unit-circle
crossings for even lengths.
