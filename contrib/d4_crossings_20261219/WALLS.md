# Fixed-coupling order for both two-label wall interactions

**[Proved.]** Consider the [positive](SECOND.md) or
[signed](SIGNED.md) modification at fixed finite values
of its wall parameters with $g>0$. For the signed case
use either the original spectator coefficient
$\kappa=\lambda^{3/2}$ or the [earlier one](EARLY.md)
$\kappa=\lambda$. For the positive case set $\kappa=0$
and retain the separate order-$\lambda^2$ term.
Assume the corresponding strict spacing and path
hypotheses at a fixed even $n$, including $s>|F|$ and
$\mu>0$. No crossing hypothesis is needed.

Put $b=n+4$, $a=(E_n+\mu)/b$, and let $j_1$ be the
ground compression of the wall contact with the factor
$\lambda$ removed. Write $f_0$ for the least eigenvalue
of the [one-path spectator coefficient](EARLY.md#compression-at-order-one-in-the-weak-parameter)
in the signed case, zero otherwise. At sufficiently
small $\lambda>0$ and large $U$, both **fixed**, all
the conclusions (5) and (6) of [the wall theorem](ORDER.md)
hold with
$$
 \epsilon_*=\lambda^2+1/U,\qquad
 a+\lambda j_1/b\quad\text{replaced by}\quad
 a+(\lambda j_1+\kappa f_0)/b .
$$
In particular the [ten-bit](TEN.md) and
[twelve-bit](TWELVE.md) interactions have physical wall
periods **14 and 16**, respectively. On sufficiently
long compatible rings the $P_{YX}$ observations in any
translation-invariant ground state at $k$ prescribed
bonds are within $C k\epsilon_*$ in total variation of
a single uniform phase of the period-$b$ pattern.
The Bragg weights are within $C\epsilon_*$ of $1/b^2$.
Incompatible rings cost a positive constant above
bulk, and an entire fixed low spectral window has
exponentially close copies with the momentum shifted
by $2\pi j/b$, including multiplicities. The constants
may depend strongly on the fixed member.

## High and order-one terms

Use the [local high elimination](LOCAL.md) and its
[improved remainder](SCALES.md). In the signed case
the high tests are conjugated by the on-site unitary
$Q$ on the X group, identity on Y. This preserves the
singleton gap, all group projectors, and the rule for
which heads enter the local inverse. The two sources
have the same input and output groups, and both reverse
parts kill an allowed XY. The commutator and same-bond
return proof is unchanged. The lift of the negative
return now uses the whole two by two matrix on the
allowed wall labels. In particular the extra exterior
operator in [the signed calculation](SIGNED.md#wall-matrix-elements)
is included. For the positive case the return is the
old contact times the unnormalized rank-one wall
matrix of (12).

In the [spacing comparison](CELLS.md) price the other
allowed label by $g$ and use the new allowed wall basis.
In the signed case use the phased species basis for the
heads, leaving the walk in exactly its certified real
coordinates. All valid paths, their group boundaries
and the long-site estimates are the same, with constants
allowed to depend on $g$. Call a gap **available** when
its length is $b$ and its interior is valid. This test
ignores the labels and isolation of its two end walls.
Continue to call a cell **good** when also its initial
wall is isolated and selected, and the coded path is
in the ground multiplet. At this stage the entire
suffix of $n$ spins is free. Write $m_*$ for the
number of sites outside good cells. The unchanged
spacing prices pay $c m_*$ and include the high fault
prices. Call these the coarse prices.

## The first weak coefficient

At a wall require isolation and either allowed label.
If there is a touching head, require it to be isolated
and allowed. Use the contact matrix $J_i$ just computed,
zero on failure. Without a touching head on a side,
the adjacent exterior spin is a free bit, since
the run has length at least three. The two-sided
exterior term thus acts on genuine bits. The lift is
local even on long gaps. It preserves all wall
positions, high faults and availability tests. In
the signed case lift the spectator perturbation on
adjacent free data spins only, meaning consecutive
sites of the same group neither of which belongs to a
boundary pair. This agrees locally on all regular
endpoints by [the single-site tests](EARLY.md).
Group these terms on each available path into $F_j$,
leaving the others as local terms on unavailable
intervals. The positive model's later spectator term
can be kept as a bounded lift of size $O(\lambda^2)$.

In path coordinates, use the [local block rotation](BLOCKS.md#lifting-the-contact)
with the following supports and ground projectors.

* For $J_i$ use the two incident paths and the **central
  wall** when both gaps are available and the central
  wall is isolated and allowed. Use the sum $G_i$ of
  the two ground-shifted path matrices and $g$ times
  the other-wall projector. The product ground space
  $P_i$ fixes just that wall and the two path grounds.
  It does not test the far wall labels.
* For $F_j$ use just the available path and its path
  ground. There is no wall test. Take $G_j$ to be
  the corresponding shifted path matrix.

These supports include every dynamical degree of
freedom needed by the indicated matrix. Controls may
look farther to read the groups. They are invariant
under the order-one lift $K^a$ and the chosen
rotations. The outer interior groups of available
paths stay fixed, so no outside isolation test,
shift or price depends on their internal coordinates.
Thus $K^a$ has commutator on each such block given by
the commutator with the indicated $G$. The high pieces
commute separately with the gates, including the one
changing the central wall between two zero labels.

With $R=(1-P)(G|_{1-P})^{-1}(1-P)$ use generators
$R J_iP-\text{adjoint}$ and $R F_jP-\text{adjoint}$
on the indicated blocks, zero otherwise. Multiply
them by $\lambda$ and $\kappa$, respectively. Use
half-steps in forward and reverse colour order.
This gives (4) of [the block calculation](BLOCKS.md)
with the sum of the two weighted generators and
the two weighted perturbations. Its bounded local
Taylor remainder beyond degree two is $O(\lambda^3)$.
The high residuals retain their payments. The mixed
high term of [the scale argument](SCALES.md) can
still be paid by coarse prices.

Each supported contact after the first commutator
has ground block $j_1P_i$ and zero matrix between
that block and the excited states. The same holds
for the spectator term with ground block $F_0$ from
[the earlier splitting](EARLY.md). Diagonalize
$F_0$ within each coded ground suffix, sending its
minimum to a fixed word on $n/2$ of the suffix spins
and leaving $n/2$ active spins arbitrary. This
identical cell operation commutes with every wall
position and coarse price test.

Subtract the two indicated minima per cell. In
perfect interiors the only first-order contribution
left on ground blocks is the nonnegative diagonal
cost $\kappa(F_0-f_0)$ per good cell. It can be
assigned to the cell start. The residuals of size
$O(\lambda)$ require a coarse failure nearby on
**both** matrix endpoints. Indeed a supported block
away from its ground requires an excited path or
wrong wall. Missing supports keep their failures
under the corresponding lifts. Scalar subtraction
can be spread over the sites of each cell, and
missing shares or incomplete on-cell costs also
require coarse failures. Every such piece is paid
as in [the first-order comparison](BLOCKS.md#what-remains-at-first-order).
The diagonal internal cost may be zero off good
cells.

## Applying pattern control

Treat all remaining bounded terms of weak degree at
least two as errors $O(\epsilon_*)$. The local lower
and entrywise absolute estimates now have the
coarse prices plus the on-cell diagonal cost.
Its value in a perfect buffer is determined by
the cell's own decoration and is independent of
gate colours. A common ground decoration exists.
Thus [the criterion with internal costs](../small_marker_order_20261219/DECORATIONS.md)
applies with the **coarse** cells for phase inference.
In particular the probability of a coarse defect and
the expected internal cost at a prescribed site
are each $O(\epsilon_*)$ in the coded frame.

The [momentum proof](ORDER.md#momentum-replication)
uses the full cost bound but only coarse defects
for a wrong phase on a base interval. Its simultaneous
cost and local matrix estimates follow unchanged.
All the new label, path and spectator gates preserve
the physical wall test. The [anchor argument](SCALES.md#physical-measurements-and-entropy)
therefore gives the stated physical probabilities.
Neither the internal price nor any velocity enters a
denominator in this pattern argument.

Codex GPT-6, 2026-12-19. No independent review.

Resolving [the next coefficient](TWO_BLOCKS.md)
gives a comparison on the full physical space with
an explicit spin chain on retained cells.
