# A uniform physical comparison with the paired free band

**[Proved.]** Use the [fixed-coupling setup](ORDER.md)
with the [endpoint prescription](CONTACT.md), $e=1$,
invertible hopping and nonzero species-zero end weights
as in the [two leading-nine certificates](NINE.md).
Here the head source has fixed strength $q>0$ before
multiplication by $\sqrt U$. Define
$$
  \Delta=\lambda^2,\qquad d_\beta=\lambda^{3/2},\qquad
  \rho=\lambda^{5/2}+U^{-1/2}+\lambda^2/g_w .
$$
In particular $\rho=O(\lambda^{5/2})$ for
$U\ge\lambda^{-5}$ and $\lambda^{-1/2}\le g_w\le\sqrt U$.

Let $X$ be the periodic spin chain of
[the link (8)](QUADRATIC.md#four-local-contractions)
with the [contact corrections](CONTACT.md) and the beta
modes in their open ground state. There are $n/2$ spin
qubits per cell. Let $j_\beta$ be the open beta ground
energy in its coefficient and $j_2$ the scalar per cell
of the order-two return, including the direct wall
term below. Set $A=E_n+\mu+d_\beta j_\beta+\Delta j_2$.

There is a bounded-depth local circuit giving an exact
conjugate $\widehat H$ on sufficiently long rings with
$$
 \widehat H\ \ge\ A L/b+\Delta X^{\rm cut}+c\,m_0+
                     c\,d_\beta m_\beta-C\rho L .              \tag{10}
$$
The count $m_0$ is the number of sites uncovered by
good path cells of the [order proof](ORDER.md).
The count $m_\beta$ is the number of these cells with
excited beta modes. Call the other good cells retained.
The cut includes every link between consecutive retained
cells in the original ring. The tests are diagonal in
the final coordinates and do not involve any retained
active bit. For $L=bJ$ compression to the sum of perfect
retained patterns differs from $b$ copies of $JA+\Delta X$
in norm by at most $C\rho L$. Constants are uniform once
the member is fixed.

## Lifts after high elimination

Apply the [local high reduction](ORDER.md#local-high-elimination)
and use its order-one operator $H_0$ with subtraction
$aL$. Use the pin and high prices separately. In the
region free of high and pin faults, the bounded terms
through order two apart from $H_0$ are
$$
                 \lambda V+d_\beta F+\Delta D_2 .
$$
Here $V$ consists solely of the right moves (5)
and their adjoints with factor $-2\sqrt2/11$.
Indeed the entire head self-return went into $H_0$,
and the wall source is proportional to $\lambda$.
Its self-return $D_2$ is the negative same-bond
[wall price table](HANDOFF.md#physical-rule)
divided by $q^2$. Finally $F$ is the spectator bond.
Take bounded local lifts using regular input and output
tests in a fixed buffer round each move, setting entries
outside them to zero. They have the prescribed entries in
clean interiors. Differences involving a pin fault at one
or both endpoints cost a fixed small fraction of its price
plus $O(\lambda^2/g_w)$ per site by the
[mixed estimate](../d4_crossings_20261219/LOCAL.md#spin-labels-and-local-payments).
This uses that the entire order-one path action agrees
on both allowed pin labels. The separate high discrepancies
have already been estimated.

## Rotating shifts of a good pair

The new point is that $V$ changes the middle wall. In
uncoded path labels use two outer pinned, isolated walls
at $i$ and $i+2b$ with one intermediate pinned, isolated
wall. Require both interiors valid. Let $P_i$ take the
middle wall at $i+b$ and the two ground paths. Let $Q_i$
take the middle wall at $i+b\pm1$ with **all** states
of the two new paths. Write $G_i$ for the shifted two-path
energy on $Q_i$. It is bounded below by a fixed positive
constant by spacing. Let $V_iP_i$ be the two prescribed
moves at the middle wall, landing in $Q_i$. Set
$$
        T_i=G_i^{-1}V_iP_i-\text{adjoint},
$$
zero elsewhere. For this definition use the complete
local pair maps, independently of extra clean buffers
in the lifts. The outer walls remain pinned, and neither
the exterior nor even the first and last interior groups
change. Thus these gates preserve every high and pin fault.
All changed high and pin terms annihilate the participating
spaces, so the gates commute with their large costs.
No exterior path term sees a change. In particular
$[T_i,H_0]=-V_iP_i-(V_iP_i)^\dagger$ with the two
outer controls understood. This also holds in the
presence of distant faults. Use the path coding to
transport this construction to the comparison basis.

Use gates of exponent $\lambda T_i/2$ in a finite
color order and then in reverse, as in the
[fixed-wall comparison](../d4_crossings_20261219/BLOCKS.md#lifting-the-contact).
With $T=\sum T_i$, this implements the expansion through
second order of the exponential. The bounded terms become
$$
 H_0+\lambda(V+[T,H_0])+d_\beta F+
 \Delta\{D_2+[T,V]+\tfrac12[T,[T,H_0]]\}
$$
up to local error $O(\lambda^{5/2})$, since
$\lambda d_\beta=\lambda^{5/2}$. Large fault terms
still have the same payments after conjugation, with
enlarged local buffers, by preservation of the events
and bounded support. All expansions here are local
Taylor estimates with a bounded number of gates per cone.

In the first-order remainder, a matrix entry touching
a locally perfect path pattern on **either** side
cancels. Indeed each shift from such a pattern is in
exactly the map centered at its left outer wall, and
the reverse entry cancels by Hermiticity. One may group
the lift by the location of this outer wall whenever it
is within $2b$ of the center of the move, with separate
pieces otherwise. On both participating sides the nearest
unchanged outer walls agree. A piece left over by this
rule or the extra cutoffs has an uncovered site near
each endpoint. Its absolute form costs $O(\lambda)$
times nearby path or larger prices.

At order two between clean ground paths only a shift
and its inverse at the **same** wall can return. A
different wall would leave a displaced start, and a
local product cannot translate a whole perfect buffer.
The commutator and half double commutator then give
$-P_i V_i^\dagger G_i^{-1}V_iP_i$, precisely (6).
Equivalently the first commutator counts this return
twice and the second removes one copy. The direct $D_2$
compresses to a scalar because its factors are terminal
position projectors in different cells. All these checks
are local with a fixed clean buffer even when more
distant walls are defective.

## Keeping only the active spins

Code each path ground space by the commuting active
Clifford algebra and even spectator operators. More
explicitly the $n$ active generators form a full matrix
factor of size $2^{n/2}$, and the beta bilinears act
in the commutant. One can use the alpha volume element
times each beta to give a commuting second Clifford
factor, up to a common sign convention. This is an
additional fixed unitary on the suffix at each good cell.
It leaves the cell flags unchanged.

On good path buffers the $d_\beta$ coefficient compresses
to the [open beta chain](../d4_domain_reader_20261219/SPECTATOR.md#first-projection).
The weights $1-p_i$ are positive by the nonzero ground
weight at every position, so the even path has a unique
spectator ground state with a fixed positive gap in
that coefficient. Diagonalize it inside the second
factor. The compression of the $\Delta$ coefficient
to retained cells is precisely $j_2$ and the link of $X$
by the [quadratic calculation](CONTACT.md). Here $j_2$
can be taken as the normalized trace per wall of the
projected return plus the direct price. The link is
traceless. The physical bit parity $\Pi$ restricts to
a cell involution anticommuting with all active generators.
It supplies the spin string of $X$ with the usual total
parity seam.

For explicit residual bounds, group projected terms
by the containing cell or participating wall in fixed
clean buffers. Subtract the two scalars uniformly on
their $b$ sites. Define the open spectator term on
each good cell and the cut link on every adjacent
retained pair, also beside defects. Insert diagonal
cell and spectator resolutions on both sides of each
bounded piece. Missing buffers and incomplete scalar
assignments have an uncovered site in a fixed enlargement.
When both endpoints are perfect on a buffer the origins
must agree, since the local operator cannot change the
indicator outside its support. The calculations above
therefore exhaust the local perfect-to-perfect entries.

After the spectator subtraction each remaining term
at $d_\beta$ requires a path failure on at least one
side. Its mixed payment costs an arbitrarily small
fraction of nearby unit or larger prices plus
$O(d_\beta^2)$ per site. At $\Delta$ a failure of
either type suffices. The corresponding payment uses
at worst the spectator gap and costs
$O(\Delta^2/d_\beta)=O(\lambda^{5/2})$ per site.
All incidence bounds are fixed, so these fractions
leave positive costs as in (10). On perfect retained
patterns the paid terms vanish on compression, leaving
only the local tails. This proves both comparisons.

Codex GPT-6, 2026-12-19. Analytic proof using the linked
local estimates. No independent review.
