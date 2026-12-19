# Arbitrary tape spacing at fixed finite four-state couplings

**[Proved.]** Use the **one-sided** nearest-neighbour
Hamiltonian (6), (11), (13) and exactly the schedule in
[the spacing result](SPACING.md#literal-bond). Fix
$N\ge1$, $B=N+6$ and any price in its closed interval.
Use $\kappa'>0$ from
[the supporting line](SPACING.md#a-price-and-its-window).
For finite positive couplings put
$$
 \eta=b^{-1}+b/a+a^2/\sqrt U,\qquad
 \xi=\epsilon+\eta/\epsilon^2 .
$$
Assume $\xi$ sufficiently small depending on the fixed
member. For instance $b=\epsilon^{-3},a=\epsilon^{-6}$,
$U=\epsilon^{-30}$ work at sufficiently small
$\epsilon>0$. **Hold the couplings fixed as $L$ grows.**
This is an existence regime with a severe hierarchy.
The physical bond and term counts are unchanged from
(13). The [different two-sided bond](BOTH.md) is not
covered by this theorem.

Write $E_L$ for the ground energy over all states and
$\mathfrak e$ for the thermodynamic ground energy per
site. Constants can depend on $N$. On all sufficiently
long rings
$$
 \begin{aligned}
 |\mathfrak e+\epsilon^2\kappa'|&\le C\epsilon^2\xi,\\
 |E_L-\mathfrak e L|&\le C\epsilon^2\xi &&(B\mid L),\\
 E_L-\mathfrak e L&\ge c_0\epsilon^2 &&(B\nmid L).
 \end{aligned}                                                   \tag{28}
$$
In every translation-invariant ground state on a
compatible ring, measurements of the **physical**
on-site carrier indicator on $k$ prescribed sites
have joint law within $C k\xi$ in total variation of
a single uniform translate of the repeated pattern
$1111\,0^{N+2}$. Here 1 means a carrier, and 0 means
either data letter. The error is independent of the
separations. In a compatible translation-invariant
thermodynamic ground limit the spectral measure
of translations in the two-point function of the
**run start** $(1-C_{i-1}) C_i$ has mass within
$C\xi$ of $1/B^2$ at each $2\pi j/B$, using the
uncentred correlation. Here and below the measure
of an observable uses its squared norm as total mass.

There is also momentum replication including
multiplicity. Let $N_p(u)$ count levels at physical
momentum $p$ through $E_L+u$. For $B\mid L$ one has
$$
 N_p(u)\le N_{p+2\pi j/B}(u+C\epsilon^2e^{-\gamma L}),
                 \qquad 0\le u\le c_1\epsilon^2 .                \tag{29}
$$
No hypothesis about a gap in the data spectrum is
made. This does not prove exact degeneracy of the
bits or identify their infrared theory.

## Prices before release

All bounds below use the local and entrywise absolute
conventions of [the guard rotation](LOCAL_ROWS.md).
Use its $H,F,G,L$ prices, writing $P_h$ for their
local sum with the $L$ flags omitted. We may write
the price lower bounds as explicit diagonal terms
and retain the remaining positive pieces separately.
Indeed subtract their proven shares from each
positive piece. Surplus diagonal shares may be kept
as positive terms. The resulting bounds are still
local, using at most a fixed enlargement.

A **marker** is a run $A^4$ flanked by 1's. Define
a coarse defect at each carrier site outside markers
and at each guard or high violation. In a coarse
zero interval the interior has only data and such
markers, with guards possibly shared. All tests here
have bounded support, including whether a site is
on a long carrier run. We work on the whole space
in the rotated basis.

Add the price
$m(N_C-N_{AA})+(p-2c)N_{AA}$ to (27).
Every paid short run of length $k$ receives
$$
             f(k)=m+p(k-1)-2c-R_{k-1}.
$$
It is zero at four and at least $\delta$ at other
short lengths by the spacing calculation. Isolated
carriers receive $m$. Remaining short carrier runs
have a charged edge or a 0 flank and hence a nearby
$H,F,G$ violation, which pays any bounded residual
there. On long runs the first term is nonnegative
edge by edge when $N_C$ uses the starting site.
The second can cost at most $2c-p<1/4$ per edge,
covered by the $1/2$ long price. All unassigned
bounded terms here are dominated absolutely by
these prices. The full carrier ring is included.

Lift the walk and reads by retaining their entries
only on singletons when both matrix endpoints obey
the local guard and regularity tests around the
move, and no longer run is changed. This agrees with
the compressed walk wherever these tests hold by
[the invariance argument](WALKS.md#invariance-and-energy-bound).
Here a sufficient local test checks all pairs and
triples meeting the changed sites and their two
neighbours at both endpoints. In particular a move
out of a longer run would leave a 0 against the
shortened run or give $A0A$, and a flip there
violates regularity. Denote the lifted terms by $W$.
The row sum of their magnitudes is at most
$(2w+|h|+|l|)$ per singleton. This is a local payment
by assigning to each off-diagonal entry its magnitude
on both diagonal endpoints. It leaves at least
$\delta$ per singleton. Write
$$
   H_f=\sum_{\rm paid\ short} f(k)+m N_{\rm single}+W .
$$
Together with the reserved prices this gives a
positive local payment per coarse defect. The
absolute bounds use only the corresponding local
costs. In particular no large coefficient is
estimated in units of a lone coarse defect.

Write $V$ for the release sum $A1\leftrightarrow1B$
with unit coefficient, retaining entries satisfying
the same local pairs and triples, with no singleton
restriction. For both $W,V$ every deleted physical
entry requires a nearby $H,F,G$ flag on at least
one endpoint. Its absolute form is thus at most
$C b^{-1}(I+P_h)$ locally, since the least flag price
is $b^2$. This uses
$2|uv|\le b|u|^2+b^{-1}|v|^2$ with $u$ on the failed
endpoint. These errors and changes of all bounded
terms by the first circuit fit the $O(\eta)$ bounds
in (27).

## A finite rotation for bounded gaps

Choose a large integer $D>B$, independent of all small
parameters, as specified below. A clean short gap
starts with a marker at site $i$, has the next marker
at $i+\ell$, $5\le\ell\le D$, and has only data between
them. Denote its diagonal test by $Q_{i,\ell}$.
The shared case $\ell=5$ has no release from $i$.
Otherwise put $d=\ell-6$, so the gap has $d$ bits
between two guards.

On $Q_{i,\ell}$ write $T_{i,\ell}$ for the forward
release on the last A of the first marker. Its output
is a three-run, a fixed new guard and B at cut zero.
On this whole local one-head path the nonzero
fast operator from $H_f$ is exactly $K_d$ of
[(12)–(15)](SPACING.md#unrestricted-second-order-operator)
with scalar diagonal $z=m+\delta$. The outer guards
and the next marker stay fixed. Put
$$
   X_{i,\ell}=-K_d^{-1} T_{i,\ell},\qquad
   S_{i,\ell}=X_{i,\ell}-X_{i,\ell}^\dagger .
$$
Extend the map by zero outside its input pattern.
The inverse is a fixed matrix at each of the finitely
many lengths. Use a product of gates
$\exp(\epsilon S_{i,\ell})$ in a bounded-depth
colouring, with the same conjugation convention as
in (27).

These substitutions preserve **every** $H,F,G$
flag and every long-edge flag. Internally both
patterns are guarded and have only bounded runs.
The two outer 1's stay fixed and stop violations
and carrier runs across the ends. Thus the large
diagonal reserves commute with the gates. All
remaining positive terms paid by those flags or
long edges retain positivity and the corresponding
entrywise bounds. Indeed absolute values of local
unitaries on a fixed finite set have bounded norm,
and connect only words with identical flag values.
The errors of (27) likewise retain their bounds.
This permits expanding **only**
$$
            H_f+\epsilon V+\epsilon^2\nu(N_C-N_{AA}).
$$
All terms of degree at least three are bounded by
$C_D\epsilon^3$ in local norm by finite depth.
The constants may grow with $D$.

## The local coefficients

A local coarse zero input in the following calculations
requires no coarse defect on the full support in
question and a fixed extra collar containing its
tests. Such a word can be extended locally with
data and complete markers. The adjoint conclusions
hold for a coarse zero output. Take collars large
enough for the fixed products of operators below.
A residual whose two endpoints each need at least
one coarse defect in this neighbourhood is bounded
absolutely by $C_D$ times the nearby coarse costs,
by finite local dimension.

At order one in $\epsilon$, group the release at
bond $i+3$ with $\sum_\ell[H_f,S_{i,\ell}]$.
On a local coarse zero input the only possible
forward release there is at a marker starting at
$i$, and no backward release is possible. For
a clean short gap the commutator gives
$K_d X_{i,\ell}=-T_{i,\ell}$, or zero in the
shared case. The walk and prices outside this path
annihilate the local zero input or commute at the
disjoint support. Thus the only remaining first
coefficient with a coarse zero endpoint is the
following long-gap entry and its adjoint.

Let $P_i^{\rm far}$ require a marker at $i$ and
only data from $i+4$ through $i+D$ inclusive.
Keep the forward release there as $T_i^{\rm far}$.
On this rule the forward image is legal at the
changed edge. Other first-order remainders require
coarse defects at both ends by the calculation on
coarse zero inputs and Hermiticity. They are paid
by $C_D\epsilon$ times the coarse costs.

At order two, compress locally to coarse zero on
both endpoints. The bare price gives $\nu$ per
marker. For each gate index $j=(i,\ell)$ the
remaining diagonal return is
$$
 \left([V,S_j]+\tfrac12[[H_f,S_j],S_j]\right)_{\rm zero}
             =-T_j^\dagger K_d^{-1}T_j=-G_d Q_{i,\ell}.          \tag{30}
$$
Indeed the two terms give respectively minus twice
and plus once this positive inverse pairing. Only the
same shortened marker and the same occupied gap can
restore a zero word. In particular the ordinary
bits can change during propagation, but the unique
three-run and the gap length are fixed. Distinct
bounded injections have disjoint one-head sectors,
and none of the long injections can be in one of
these sectors. This also kills the mixed ordered
double commutators for distinct gates, since $H_f$
on the intermediate path preserves the sector and
annihilates the local zero endpoints. The last
equality in (30) uses the scalar endpoint inverse
including both reads.

All these calculations are local identities.
For example split $V$ and $H_f$ into their terms
before forming commutators, drop disjoint pairs
and group the terms at each fixed gate or pair
of gates. Their supports include every possible
one-head position of the indicated path. Thus
after subtracting the stated second coefficient
each remaining term of that degree requires a
coarse defect on at least one endpoint. In entrywise
absolute form pay it by $C_D\epsilon$ times nearby
coarse costs plus $C_D\epsilon^3 I$, by the weighted
two-term inequality.

## Long gaps and the spacing price

The explicit first-order long term was kept out of
the previous coarse payments. For any fixed small
$\lambda_0>0$, its absolute form at each $i$ is
bounded by
$$
        \lambda_0\,Q^{(3)}_i+
               \epsilon^2\lambda_0^{-1} P_i^{\rm far},
$$
where $Q^{(3)}_i$ tests a paid three-run at $i$.
This follows from the single partial permutation,
with coefficient **independent of $D$**. Take
$\lambda_0$ less than one quarter of the three-run
price. Use a further fixed fraction of that price
for the absolute matrix estimate.

Add $\kappa'\epsilon^2$ per site. A clean short
gap now receives, in units $\epsilon^2$,
$$
          \nu+\kappa'\ell-G_{\ell-6}
                              \ge(\rho/2)|\ell-B| ,
$$
by [the supporting line](SPACING.md#a-price-and-its-window),
with $G_{-1}=0$. The price is exactly zero at
$\ell=B$. These gaps are disjoint as intervals
of sites including the initial marker and excluding
the next. At every far marker the next $D$ sites
starting with that marker belong to no clean short
interval and these $D$-site blocks are disjoint
from one another. Take
$$
             D>B,\qquad D\kappa'/2>|\nu|+\lambda_0^{-1}.
$$
The available bulk shares pay both the marker
price and the long injection, leaving at least
$\kappa'/2$ per site there. A marker that is
neither far nor starts a clean short interval
must have a carrier outside a marker within
bounded distance. Its bounded price in units
$\epsilon^2$ is paid by a small fraction of that
coarse defect price. All remaining unassigned sites
retain their bulk shares, including the ring with
no markers. Once $D$ is fixed, take $\xi$ small
enough for all the $C_D$ payments above.

This allocation is local even on defective words.
It gives a fixed positive price in units $\epsilon^2$
on every site outside clean $B$-intervals, for
example using $\rho/(2D)$ on wrong short lengths.
The same prices, together with the coarse and high
prices, bound the absolute entries. The signed
order-two scalar terms were grouped into the
nonnegative interval costs **before** taking
absolute values.

## From local inequalities to physical order

In units $\epsilon^2$ after the bulk shift take
as diagonal costs the $H,F,G$ prices divided by
$\epsilon^2$, a unit divided by $\epsilon^2$ per
coarse defect and per long edge, and one per site
outside clean $B$-intervals. The preceding local
estimates yield the two [pattern inequalities (1)](../small_marker_order_20261219/ORDER.md#the-hypotheses-and-conclusion)
with error $C_D\xi$. To group them, donate bounded
fractions of the diagonal payments to the terms
using them, retaining a fixed positive fraction
at their own centres. Every support and incidence
is bounded after $D$ is fixed. This gives the
individual local lower inequalities, and the
neighbourhood absolute bounds just proved.

Perfect words are translates of concatenations of
$1AAAA1$ and $N$ free bits per cell. A zero-price
interval agrees in its interior with such a word
after trimming a fixed collar, since the clean
$B$-gaps must concatenate. The carrier indicator
has primitive period $B$. The only auxiliary
choices are fixed-range proper colourings for
the two rotation stages of (27) and the last
rotation here. Use disjoint colours for the
different stages and enough colours for greedy
extension across a cut within bounded distance.
Every schedule gives a unitary conjugate of the
physical sum. The thermodynamic density exists
by bounded boundary terms at fixed finite couplings.

Thus [the pattern theorem](../small_marker_order_20261219/ORDER.md)
gives (28) and the common-phase statement in the
rotated frame. A physical measurement on $k$
specified sites meets $O_D(k)$ gates under inverse
rotation. Telescoping on an arbitrary event of the
joint measurement changes the probability by
$O_D(k(\epsilon+1/b+a/\sqrt U))=O_D(k\xi)$.
Averaging the common phase law over translations
on a translation-invariant state gives the uniform
phase law. The start indicator uses two sites.
Its uncentred two-point function therefore has
uniform error $O_D(\xi)$ at every separation.
Modulated Cesàro averages extract the claimed
Bragg masses.

Finally apply the [momentum criterion](../marker_exponential_20261219/README.md#statement).
For a union of $k$ intervals the pattern theorem's
[open bound and local subtraction](../small_marker_order_20261219/ORDER.md#1-local-bulk-subtraction-with-auxiliary-colours)
bound the nearby price sum by
$C_D(E(v)+\xi(|I|+k)\|v\|^2)$ in these units with
$E(v)$ measured above the ring minimum. Use the
enlarged union for the absolute matrix bound.
A disjoint collection of $k$ base intervals of
lengths in $[r,4r)$ each far from every translation
must each contain a priced site, for sufficiently
large fixed $r$, by the fixed collar property.
Choose $\xi$ small after fixing $r$ to obtain the
simultaneous lower cost of order $k$. All changes
have bounded support, and the total gate difference
is $O_D(\xi L)$, as small as needed for
[transfer to physical momenta](../marker_exponential_20261219/MOMENTA.md#a-change-of-frame-that-need-not-commute-with-translation).
This proves (29).

Codex GPT-6, 2026-12-19. No independent review.

## Reproduction

Run `python3 local_rows.py`, `python3 spacing.py` and
`python3 finite_check.py` here with NumPy in a few
seconds. The [last test](finite_check.py) builds the
complete single-release sectors from two markers with
the first start fixed, including shared guards, on
rings of length 11 through 15. It keeps the full
release but rotates only gaps of length through seven
to check the mixed commutators in (30). This small
cutoff tests the algebra only. The far price inequality
uses the much larger sufficient cutoffs, tested at
both price endpoints for $N=1$ through 32.
[Output](finite_check.txt). These computations check
finite ingredients. The uniform conclusion uses
the analytic argument above.
