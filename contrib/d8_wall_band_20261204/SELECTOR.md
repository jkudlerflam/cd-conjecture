# Selecting the wall spacing at scalar order

**[Proved.]** A positive unit boundary potential on the two express
heads and a tunable chemical potential for the wall sites select the
prescribed spacing at order $\lambda^2g^0$. This version has the
same unbounded leading-mode theorem. On each sufficiently long
compatible finite ring its ground space lies in the union of translates
of the target sector for sufficiently small $t>0$. The latter
threshold may depend on ring length.

Add the two projectors onto $P X_A,P X_B$ to the repeated bond.
Give each wall site the additional on-site energy $\nu\lambda^2$
in either internal state. All other rules and scalings are as in the
[eight-state bond](DERIVATION.md). Write $m$ for the number of bulk
sites between two walls and $M=n+2$ for the desired value. An
isolated wall has two bulk flanks. At order $\lambda$, adjacent walls
lose at least one missing zero flank, and occupied endpoints have a
positive cost. The target, every pattern of isolated walls with zero
endpoints and the wall-free vacuum have zero energy at this order.

## The finite-length cost of a virtual pair

For $m\ge1$ let $h_m$ be the two-rail tree from the derivation, now
with $m$ vertices on each rail and an extra 1 on $X_0$. For adjacent
interval lengths $m,l$, define

$$
F(m,l)=\langle X_{m-1},D_0|
(h_m\otimes I+I\otimes h_l)^{-1}|X_{m-1},D_0\rangle .
$$

With at least three isolated walls, the scalar vacuum energy at order
$\lambda^2$ is exactly $\sum_{\rm walls}[\nu-2F(m,l)]$. A
second pair port must remove both heads at the same wall. The factor
two is the number of orthogonal source orientations. The formula also
applies when an interval consists of one bulk site.

Define $F_\infty$ using a semi-infinite pure express chain for the
left leg, viewed from its end, and the two semi-infinite joined arms
for the right leg, viewed from $D_0$. Put
$\delta(m,l)=F_\infty-F(m,l)$. The required estimates are

$$
\delta(m,l)>0,\qquad
\delta(m,l)\ge b_m=\frac{2}{3(2D+2a+4)^{2m}},\qquad
\delta(M,M)\le B_M=\frac{2+4^M/D}{D^{2M}} .
$$

In particular the lower bound for a short interval holds uniformly in
its neighbour.

Split the deficit by replacing the left tree first, keeping the actual
right tree, and then replacing the right tree. For a right-tree
spectral value $E$, put $b=D+a+E$. The infinite left endpoint
Green function is the small positive solution $r=1/(b-r)$.
The finite left Green function is obtained by iterating
$f_b(y)=1/(b-y)$ a total of $m-1$ times starting at

$$
x=\frac1{b+1-\eta_m(E)},\qquad
\eta_m(E)=\langle 0|(E+aI-w\,\mathrm{Adj}(P_m))^{-1}|0\rangle .
$$

This is elimination from the low rail across the extra boundary
potential and out to the express tip. The spectral row bounds give
$1\le E\le a+D+3,\ 0<\eta_m\le1/(a-2w)\le1/3$. Thus

$$
r-x=(1-\eta_m+r)rx>0,\qquad
r-f_b(y)=r f_b(y)(r-y).
$$

The initial deficit is at least $2/[3(b+1)^2]$. Each iteration
multiplies it by at least $b^{-2}$. For the upper bound
$x\le r\le1/(b-1)$, the initial deficit is at most $2r^2$, and
each multiplier is at most $r^2$. Integrating against the right
spectral probability gives a left deficit between $b_m$ and
$2D^{-2m}$. It is the positive unit boundary potential that makes
this comparison immediate.

For the right replacement the left spectral probability is now
supported on $[D+a-2,D+a+2]$. At each such $E$, expand the right
resolvent as walks, using the positive inverse diagonal and the absolute
hoppings. All terms are nonnegative since the tree is real with
negative hoppings. The finite tree is a principal truncation of the
infinite one. A return walk from $D_0$ visiting an omitted vertex
has at least $2l$ hops. Its total contribution is bounded by

$$
\frac{1}{D+6}\sum_{k\ge2l}\left(\frac{2}{D+6}\right)^k
\le\frac{4^l}{D^{2l+1}},
$$

using $a=4$, degree at most two, and edge weights at most one.
The right deficit is nonnegative. This proves the estimates.

## A rational choice of chemical potential

Choose $D$ large enough for the band argument and

$$
2b_{M-1}>(5M+5)B_M.
$$

Such a choice exists at every fixed $M$ since the two sides scale
as $D^{-2M+2}$ and $D^{-2M}$. Let

$$
\kappa=5B_M,\qquad
\nu=2F(M,M)-\kappa(M+1).
$$

At rational $w,D$ this is a finite rational prescription. The
reference scalar energy per physical site is $-\kappa$.
The excess assigned to a cell of length $m$ with next length $l$
is

$$
\kappa(m-M)+2[\delta(m,l)-\delta(M,M)] .
$$

A target cell followed by another target costs zero. A target
followed by a defect can lose at most $2B_M$. Assign that loss
to the following defect. A long defect then contributes at least
$\kappa-4B_M=B_M$. For a short defect $1\le m<M$, its contribution
after the same charge is at least $2b_{M-1}-M\kappa-4B_M>B_M$.
This proves strict selection for any number of isolated walls at least
three, including arbitrary mixtures of lengths.

For zero walls the scalar energy is zero. For $s=1,2$ isolated walls
the two ports can interfere, so bound them jointly. From the pinned
vacuum the pair source has norm at most $\sqrt2\,s$. The sector with
two heads has energy at least $2(a-3)$ by row sums. Its total scalar
energy, including the wall chemical potential, is at least
$-s|\nu|-s^2/(a-3)$. The target beats these sectors on compatible
rings of length $L$ whenever
$\kappa L>2|\nu|+4/(a-3)$. Patterns with adjacent walls already
lose at order $\lambda$. This exhausts all wall-position sectors.

On each fixed ring the sector set is finite. The strict lower-order
comparisons persist for sufficiently small $t$ under the
finite-dimensional Schur bounds. Translation-related ground sectors
have the same energy. To make the allowed $t$ uniform as
$L\to\infty$ one would need a bound on higher-order **differences**
between sector energies. The extensive norm error in a fixed-ring
expansion does not supply that bound.

The extra express potential changes the denominator in the large-$D$
filter to the determinant of $z+C_D+|0\rangle\langle0|$. The
endpoint cofactor and its normalized limit stay one, and the right low
resolvent has the same limiting $A$. The factorial transfer,
signature and simple-root proof therefore all apply with these selector
controls. [Band proof](shift/SIGNATURE.md) · [Exact finite checks](check_selector.py)
