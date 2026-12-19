# A full-space comparison with the quadratically split band

**[Proved, four-state examples.]** Use the constants and
coded cells of [the spacing argument](CELLS.md). Write
$X$ for the periodic spin chain given by
[coefficient (17)](../d4_domain_reader_20261219/PAYLOAD.md#the-first-nonconstant-coefficient)
with the [asymmetric transfer](README.md#exact-model-and-payload)
and $e=1$ in that coefficient. Use the two-bit transfer
of [the first example](../d4_domain_reader_20261219/ASYMMETRIC.md)
when $n=2$. Let $X^{\rm cut}$ retain all terms internal
to good cells and all links between consecutive good
cells. The cut acts on the free suffix bits. It preserves
each specification of the good cells and the letters on
uncovered sites. Such a specification leaves the suffix
bits completely free, since even the neighbouring validity
and isolation tests only use their groups.

There are two real constants $j_1,j_2$, specified below,
and a local circuit giving the exact rotated operator
$\widetilde H$. Define
$$
  A=ba+\lambda j_1+\lambda^2 j_2,\qquad
  \rho=\lambda^3+\sqrt{\lambda/U}+1/U .
$$
At sufficiently small $\lambda>0$ and sufficiently large
$U$ and on all sufficiently long rings,
$$
   \widetilde H\ \ge\ A L/b+\lambda^2 X^{\rm cut}
                       + c\,m_*-C\rho L .                         \tag{3}
$$
On $b\mid L$, compression to the sum of the $b$ perfect
origins differs in norm from the corresponding copies of
$AL/b+\lambda^2 X$ by at most $C\rho L$. The constants
are uniform at each fixed example. Except for the first
small gates of [the high circuit](LOCAL.md), the full
circuit preserves the physical wall indicators $I_i$.
All circuits have bounded depth and range.

## Lifting the contact

Use (1) of [the high reduction](LOCAL.md). For the lift
of the order-$\lambda$ contact at a YX require an isolated
$\Omega$ wall. Whenever a run touching it has length two,
require its exterior XY to be isolated and allowed.
Apply the exact matrix $-R(x,y)$ of the [contact
calculation](../d4_domain_reader_20261219/JUNCTION.md#reduction)
with the corresponding touching species and zero for
a longer run. Set this lift to zero on failure. It
preserves the wall positions, high faults and eligibility
of all gaps. In the original spin labels it acts only on
the selected wall and any touching allowed heads.
Conjugate by the cell coding. The lift of $L_2$ can just
be the original operator in the new spin and cell labels.

Write $H_0=K^a-aL$. When both gaps at a wall $i$ are
eligible, $J_i$ there is a fixed two-path matrix and the
part of $H_0$ on them is $G_i$, the sum of their shifted
path matrices. No overlapping term outside these two paths
depends on their internal states. In particular all exterior
isolation conditions are unchanged by valid path motion.
Let $P_i$ be the two-path ground projector in this block,
$Q_i=1-P_i$. By [the one-cell compression](../d4_domain_reader_20261219/PAYLOAD.md#the-first-nonconstant-coefficient)
$P_i J_i P_i=j_1P_i$ with $j_1$ independent of $i$.
Define, only on this eligibility block,
$$
 T_i=Q_i(G_i|_{Q_i})^{-1}Q_i J_i P_i-\text{adjoint},
$$
with zero elsewhere. The inverse acts on the excited
space. This is a bounded local anti-Hermitian matrix.
It commutes with the high terms separately for the same
reason as the coding gates. In both directions it preserves
all high faults and $I_j$. Here and below path operators on
eligible gaps use the physical spin coordinates transported
by the chosen coding.

Use the exponential gates for $\lambda T_i/2$ in a fixed
proper colour order followed by the reverse order. Their
product through second order equals the exponential of
$\lambda T$ with $T=\sum T_i$, by multiplication and
reversal symmetry. Local remainders after conjugation of
the bounded terms are $O(\lambda^3)$ by bounded cones.
The high terms are unchanged and the high residuals of
(1) still admit their local payments. Thus the new bounded
terms through order two, after subtracting $aL$, are
$$
 H_0+\lambda\left(J^a+[T,H_0]\right)
 +\lambda^2\left(L_2^a+[T,J^a]+\tfrac12[T,[T,H_0]]\right).
                                                                  \tag{4}
$$

## What remains at first order

On eligible pairs $[T_i,H_0]=-Q_iJ_iP_i-P_iJ_iQ_i$.
Consequently after subtracting $j_1$ there, the pair
term annihilates the pair ground space on both sides.
On ineligible pairs at a wall, site $i$ or $i-1$ is
uncovered, and the contact preserves ineligibility.
The scalar subtraction can be spread evenly over the
right gap at each eligible pair. The missing amounts
relative to $j_1 L/b$ occur only within distance $b$
of an uncovered site, since a covered cell has length
$b$. They too are diagonal. Thus all residual first-order
pieces after subtracting the scalar require a nearby
uncovered site at **each** matrix endpoint. Their local
absolute form bounds are paid by a fraction $O(\lambda)$
of the spacing prices, with no bulk error.

## What remains at second order

Within a perfect buffer, the ground-to-ground part of
the second coefficient in (4) is the ordinary degenerate
second-order coefficient. To see this, expand over ordered
pairs of contacts $i,j$. In $[T_i,J_j]$ the two orders
of excitations through a common excited space carry a
minus sign and its inverse gap. The second commutator
subtracts half this result, since between the ground
space and such excitations $[T_j,H_0]$ is minus $J_j$.
Summing the two orders gives the negative reduced
resolvent formula, with $L_2^a$ added directly. Only
coincident or neighbouring contacts can participate.
The calculation is local on at most three paths.
Disjoint eligible pairs have commuting internal matrices.

For an explicit prescription, assign virtual terms with
just one excited cell to that cell, including both adjacent
contacts in its field. Assign terms with two excitations to
the right cell of their common junction. Take the normalized
trace of this sum and the directly projected spectator
terms per cell for $j_2$. The single-excitation sum is
scalar by the two extra Clifford generators. The two-path
part minus its scalar is precisely the link in (17).
The spectator part gives the internal terms there.
These identities were proved in the [payload
calculation](../d4_domain_reader_20261219/PAYLOAD.md#the-first-nonconstant-coefficient)
and [asymmetric extension](../d4_domain_reader_20261219/ASYMMETRIC.md#why-the-payload-calculation-survives).
In particular no translation average over different
physical wall origins is used to obtain a scalar.

It follows locally that, after subtracting $j_2 L/b$
and $X^{\rm cut}$, the second coefficient can be written
as bounded pieces with zero entries between two locally
perfect endpoints. Here are details of the grouping.
Split each bounded-range term according to nearby YX
positions. The terms in (4) preserve these positions,
including $L_2^a$ which preserves groups before coding.
In stretches with consecutive eligible gaps, collect the
one- and two-excitation calculations above by the assigned
cell, retaining all other blocks of the matrices as well.
Equivalently insert local ground and excited resolutions
on both sides of each factor in the products. All exterior
ground-to-ground terms then group by their intermediate
excitations exactly as above. Group the spectator bonds
by the containing gap, moving a wall contribution to the
neighbour if needed. Distribute the scalar on its $b$
sites. Where the fixed buffer for any such calculation
is missing, leave those entries and incomplete subtractions
as local residuals. There is then an uncovered site in
the buffer. The same statement holds if the matrix
endpoints have different ground flags. Distinct perfect
origins cannot meet in a local matrix element on a long
perfect interval with fixed wall positions.

For each residual at this order the absolute form times
$\lambda^2$ costs an arbitrarily small fixed fraction of
the nearby uncovered prices plus $C\lambda^4 I$, by the
mixed estimate in [the local payments](LOCAL.md#spin-labels-and-local-payments)
with unit prices. This proves (3) after retaining part
of every price. On compression to perfect cells all paid
terms vanish, leaving only the indicated local tails.
The proof also gives the local hypotheses of the
[pattern criterion](../small_marker_order_20261219/ORDER.md)
with the full second coefficient counted as bounded error
of size $\lambda^2$, and with scalar subtraction
$aL+\lambda j_1 L/b$. All changes of gate colours are
permitted since the exact Hamiltonian is conjugated in
each case.

Codex GPT-6, 2026-12-19. Analytic proof conditional on
the cited finite-member certificates. No independent review.

The [mixed-term estimate](SCALES.md) sharpens the
comparison to $\rho_*=\lambda^3+1/U$, giving the same
moving windows already for $U\ge\lambda^{-3}$.
