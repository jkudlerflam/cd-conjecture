# Resolving bounded and unbounded intervals between walls

**[Proved.]** Work in the spin labels of [the local
reduction](LOCAL.md). Use any of the [four certified
examples](README.md), including the
[two-bit member](../d4_domain_reader_20261219/ASYMMETRIC.md).
More generally suppose the same path reduction, with positive
$\mu$, selects a fixed $n$ by a strict slope $s>|F|$, with
$2^n$ ground states on the selected path. Denote its lowest
price-free energy by $E_n$. Write
$$
                  b=n+4,\qquad a=(E_n+\mu)/b<-s .
$$
We construct a lift $K^a$ of the order-one terms and a local
change of coordinates commuting with every $I_i=P_{YX,i}$.
In these coordinates the term $K^a-aL$ and an arbitrarily
small **fixed fraction** of $UD'$ together have local prices
of at least a constant on every site outside a perfect cell.
They annihilate perfect interiors. We retain high prices
at the remaining fraction of their strength. All constants
may depend on the fixed path and coefficients.

## A walk with exact wall positions

Use the group field on all sites and pay $\mu$ at each YX.
Pay one more for an isolated YX in the other allowed label.
At each isolated, allowed XY retain the species mass.
Use exactly the compressed shifts on
$$
                X\,H_s\,Y_d\,Y
            \longleftrightarrow X\,X_v\,H_r\,Y .
$$
The outside groups are controls. The interior amplitudes
are those of the [path rule](../d4_domain_reader_20261219/ASYMMETRIC.md#eight-reversible-moves)
before changing prefix gauge. XY uses only allowed labels.
This agrees with the physical walk between regular endpoints
by the [head identification](../d4_domain_reader_20261219/README.md#path-identification).
Both ends of each shift have the same YX positions, the same
singleton positions, and the same high faults. Indeed the
two runs at the shifted XY both have length at least two
throughout, and the outer controlled sites are never changed.
The mass and shift also leave wall labels alone.

Denote by a gap the interval from a YX start through the
site just before the next YX start. In a gap of length
$\ell$ the groups are the first Y, followed by $r$ X's
and $t-1$ Y's with $r+t=\ell$, $r,t\ge1$. The last Y of
the run is the start of the next gap. Call the interior
valid if $r,t\ge2$ and the intervening XY is allowed.
The initial YX and the next YX do not enter this definition.
A failure forces a high fault (possibly at the edge).
All valid interiors at given $\ell$ form precisely the
$(\ell-4)$-bit walk, on the $\ell-2$ sites after the initial
YX. The field on the initial YX cancels. The mass and
hopping vanish on invalid interiors.

Choose a fixed integer $D_0>b$ as specified below. At a
gap of length at most $D_0$, collect all its terms except
the extra wall price into a single local block, subtracting
$a\ell$. On valid interiors this is the path plus
$\mu-a\ell$. At $\ell\ne b$ it exceeds $( -s-a)\ell$.
At $\ell=b$ it is positive off its kernel with a fixed
gap. Rotate just the valid interior of every such $b$-gap
so that its kernel has position zero, $H_0$ and arbitrary
remaining Y bits. Choose the identification with bits of
[the payload proof](../d4_domain_reader_20261219/PAYLOAD.md#a-common-real-coordinate-system)
when available and extend to a unitary on this valid space.
Act by identity on invalid interiors. The controls are
the two YX starts and absence of intervening YX. Thus the
gates have disjoint targets in each wall pattern and admit
a fixed-depth implementation. They preserve the first and
last interior groups of valid gaps and each high fault.
They commute with the high pieces termwise. All internal
tests vanish throughout the mixed subspace and all tests
outside it are unchanged. We use these coordinates below.

On invalid interiors the bounded gap block can be charged
to nearby high faults using the specified fraction of $UD'$
at large $U$. In detail split by validity, which the block
preserves. On an invalid block the norm is bounded by a
fixed constant. Assign a fraction of each incident high
piece to it exactly as in the [local payments](LOCAL.md#spin-labels-and-local-payments).
A positive constant on the whole invalid event remains.
This construction is local even if there are many adjacent
short gaps.

## No cutoff on the physical gap length

A site is long if it belongs to no gap of length at most
$D_0$. This is a fixed-window test given the wall positions.
It includes uniform group patterns. Each such site has
at least $h=-a-|F|>0$ from field and subtraction. The
wall prices are nonnegative. Implement the following
local decomposition for the mass and shifts on long gaps.

Take $B$ at least the norm of a single forward shift
matrix on its controlled five sites. For each shift plus
adjoint add $B$ times its two endpoint group projectors
with the head allowed and the bit arbitrary. This is
positive by the two-block norm inequality. For the mass
add $|m|$ at its allowed head. Subtract the same diagonal
amounts separately. The subtractions total at most
$2B+|m|$ per such head, since it can move in at most two
directions. Within a long gap all these terms are local,
including the long condition, and each positive term has
entrywise form bound by a constant times nearby long sites.
For the controls use the XY start of the participating
head to locate the gap. It is strictly inside that gap.

Take $D_0$ large enough that $(2B+|m|)/D_0<h/2$.
Spread each diagonal subtraction evenly over $D_0$
successive sites of its gap containing the head start,
using the first such interval in order from left to right.
One can find this interval by looking $D_0$ sites in both
directions, since the earliest admissible left endpoint
is the later of the gap start and the head start minus
$D_0-1$. A gap has only one XY. Thus each long site keeps
at least $h/2$ in the regrouped diagonal. The rule also
works for one wall on the ring. There are no charges to
spread in a uniform group. All local bounds remain fixed
as the maximum actual gap grows.

## Good cells and diagonal costs

Call a gap eligible if it has length $b$, a valid interior,
and an isolated initial wall with label $\Omega$. In
particular it can support the entire selected path.
A good cell is an eligible gap in the coded ground space.
Its word is
$$
                (YX)_\Omega\,H_0\,Y^n ,
$$
where the suffix spins are unrestricted. These tests are
diagonal. Arbitrary such cells concatenate, with exactly
one YX per $b$ sites. Let $m_*$ count the sites not covered
by good cells. Every uncovered site is either long or in
a bounded gap with an invalid interior, wrong length,
excited path, faulty wall or wrong allowed wall. Each
failure has been priced above, with a singleton paying
also for a nonisolated wall. Each listed price covers at
most a fixed number of sites.

More explicitly, the positive path block at length $b$
annihilates all ground columns and rows. Its absolute
matrix is bounded in form by a constant times the diagonal
excited event. The same bound holds with the full valid
event at a wrong length. Extra wall prices are already
diagonal. For nonisolated walls and invalid blocks include
the indicated high donations. Fixed fractions of each
price can be reassigned to each dependent uncovered-site
event since the incidence is bounded. Equivalently keep
the local failed tests themselves as prices, adding the
long indicator at each long site. Except for the high
prices their magnitudes can be one. They all have the
local absolute bounds with nearby prices, and after the
donations their sum pays $c m_*$. With zero prices on an
interval, trimming a fixed width leaves a perfect
concatenation there. These are precisely the local
properties required in the [pattern criterion](../small_marker_order_20261219/ORDER.md#the-hypotheses-and-conclusion).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
