# A pole in a single inverse pair

Use the [seven-state bond](../d7_majorana_20261218/README.md)
with the same two B contacts, the same exchange and the same wall costs.
Throughout $n\ge2$ is even, $m=n+2$, $a=4$. We use the transfer $T$
and skew path $J$ from the [band derivation](../d7_majorana_20261218/BAND.md).
Write
$$
 s=w/(2a),\quad e=1/R,\quad D=\rho[2+(m-1)\rho],\quad
 q=\frac{\xi}{a(m+1)R^3D^2},\qquad u=q s^{2n-2}h .
$$
This is an invertible rescaling of the exchange control in the
positive parameter region. The letter $e$ in this proof always
denotes inverse fast hopping.

## Normalization with a finite slow hopping

Divide the alpha symbol inside $i$ by $qs$ and take congruence by
$\operatorname{diag}(s^{-j})$. The resulting determinant, multiplied
by $z^n$, is
$$
 Y(z)=z^n\det(zU-z^{-1}U^t+hJ(s)),\qquad
 U_{ij}=\frac{T_{ij}}{q s^{i+j+1}},\quad
 J(s)_{i,i+1}=s^{2(n-2-i)} .
$$
The subdiagonal is fixed by skew symmetry. $Y$ is reciprocal because
$n$ is even. Its coefficients are rational functions of $e,w,\rho,h$
by the finite pair inverses. The common $\xi$ cancels.

First send $e$ to zero at fixed $w,\rho>0$. There is a rational
specialization
$$
 U^0_{ij}=[1+\rho(i+1)]\,C_{ij}(w)\,[1+\rho(m-1-j)],
 \qquad C_{ij}(0)=\binom{i+j+1}{j}.                           \tag{1}
$$
Indeed in the Parseval formula of the band proof, the fast B leg on
the left contributes the endpoint row of $J_m^{-1}$ at site $i+1$,
that on the right at site $j$. Multiplication by $D$ gives exactly
the two linear factors above. With $A=aI-w\operatorname{Adj}(P_m)$,
$$
 C_{ij}(w)=\frac{2a}{s^{i+j+1}}\,
    [(A\boxplus A)^{-1}]_{(0,0),(i+1,j)} .
$$
The shortest walks give the stated value at $w=0$. These limits on
positive open sets remove any spurious negative powers of $e$, then
$w$, in the rational functions over the remaining parameters. In
particular (1) is a polynomial identity in $\rho$ for the specialized
matrix. Negative $\rho$ below is used only in this algebraic identity.

At $e=w=\rho=h=0$ in this order the normalized equation has $2n$
simple roots on the unit circle away from $\pm1$, by the Pascal
congruence. This uses only that $n$ is even. Real reciprocal
coefficients keep those roots on the circle under small real
perturbations, since $1/\bar z$ lies near the same simple root.
First take $h\ne0$ small, then $w,\rho>0$ small in order. The
[scalar test](../d7_majorana_20261218/SELECTOR.md) can be met
strictly by choosing $\xi>0$ sufficiently small and $R$ sufficiently
large. All strict conditions persist in a nonempty open set of finite
controls. The beta gap follows from even $n$ and $u\ne0$.

## Transitivity for the specialized family

Write $Y_0$ for $Y$ at $e=0$. It is irreducible as a polynomial in
$z$ over $\mathbb C(w,\rho,h)$. We give details because irreducibility
just at the unperturbed grid of angles would be false.

For $n\ge4$ specialize $w=\rho=0$. The determinant before multiplication
by $z^n$ is
$$
 P_n+(hx+h^2)P_{n-2},\qquad x=z+z^{-1},\qquad
 P_r=\frac{z^{r+1}+z^{-(r+1)}}{z+z^{-1}}\quad(r\ \text{even}).
$$
As Laurent polynomials $P_n$ and $P_{n-2}$ are coprime. The roots of
each are simple after removing $\pm i$ and a common root would
satisfy $z^4=1$. As a quadratic in $h$ over $\mathbb C(z)$ the
discriminant after making it monic is $x^2-4P_n/P_{n-2}$. It has a
simple pole at any zero of $P_{n-2}$, so it is not a square. Primitivity
in the Laurent ring and the nonzero constant term after multiplying
by $z^n$ give irreducibility in $z$ over $\mathbb C(h)$.

For $n=2$ specialize only $w=0$ and write $V=U^0|_{w=0}$.
The determinant has the form
$$
 (\det V)(z-z^{-1})^2+b^2+bhx+h^2,\qquad b=V_{01}-V_{10}.
$$
Its discriminant in $h$ is
$-(z-z^{-1})^2(1+2\rho)^2(3+18\rho+11\rho^2)$.
The last factor has distinct roots, giving the same irreducibility
over $\mathbb C(\rho,h)$.

Both specializations preserve degree $2n$. To lift the conclusion,
work in the polynomial ring of the parameters localized at the
specialization, where all entries are regular and the leading
coefficient is a unit. After making the polynomial monic, monic
factors over the fraction field have coefficients in this ring by
Gauss's lemma. A proper factorization would specialize to one of
the same degrees. This proves the assertion. In particular every
root of $Y_0$ can be carried to any other by a splitting-field
automorphism, by extending the isomorphism of the simple root fields.

## Why the slow hopping must still be present

Put $\rho_*=-1/(m-1)$, $v=\rho-\rho_*$, and work over
$\mathbb C(w,h)$ with $v$ as a formal parameter. Exactly column
zero of (1) vanishes at $v=0$ and the determinant has a simple zero
there, since $\det C(0)=1$. The coefficient of $z^{2n-1}$ in $Y_0$
at $v=0$ is nonzero. Indeed one must replace column zero by
$hJ(s)_{\bullet,0}=-h s^{2(n-2)}|1\rangle$. The complementary
minor of $C(w)$ with row 1 and column 0 removed is nonzero already
at $w=0$. For columns $j=1,\ldots,n-1$ the entries there are
$(i+2)\cdots(i+j+1)/j!$. Divide each row by $i+2$ to obtain
polynomials of consecutive degrees starting at zero, evaluated on
distinct row indices. Their determinant is a nonzero Vandermonde
times the leading coefficients. Setting $w=0$ prematurely in the
skew link would lose this argument for $n>2$.

By reciprocity, the coefficient of $z$ is also a unit at $v=0$,
while the constant coefficient has a simple zero. There is a
unique formal power series root $r$ with zero constant term, of
order one in $v$. Recursively the unit derivative determines the
next coefficient. Its reciprocal has a simple pole. Divide by
$(z-r)(1-rz)$, first from the leading end for $z-r$, then from the
constant end for $1-rz$. The remaining polynomial is reciprocal up
to sign with both outer coefficients units in $\mathbb C(w,h)[[v]]$.
Consequently all remaining roots and their inverses are integral
over this ring. Precisely one inverse pair can carry a valuation.

## Independence of the angles on every open set

Let $z_1,\dots,z_n$ choose one root from each inverse pair of $Y_0$.
Over the constants $\mathbb C$ there is no nonzero relation
$$
 \sum_j c_j \frac{\partial_\rho z_j}{z_j}=0.                       \tag{2}
$$
Indeed differentiation extends uniquely through separable algebraic
extensions, by differentiating each minimal polynomial. Hence it
commutes with automorphisms fixing the parameter field. Carry an
index with $c_j\ne0$ to $r$ by transitivity, then embed the splitting
field into a finite splitting extension of $\mathbb C(w,h)((v))$.
The other selected roots are units in the integral sense just proved.
Sum (2) over the local Galois group. Each logarithmic derivative
becomes that of the product of the conjugates counted with multiplicity.
For the other roots this product and its inverse are integral and
belong to the base Laurent field, hence are power series units. Their
logarithmic derivatives have zero residue. The selected $r$ gives
residue $c_j$ times the extension degree, a contradiction. This
argument requires no choice of fractional-power expansions.

The same independence holds at variable finite $e$. Work over the
splitting field of $Y_0$ and lift its distinct roots recursively to
power series in $e$. The leading and constant coefficients of $Y$
are units for this operation over the generic parameter field.
All roots are thus accounted for and inverse pairs lift to inverse
pairs. An identity (2) at variable $e$ would specialize at $e=0$
to one just excluded. Differentiation in $\rho$ here acts coefficient
by coefficient, with $w,h,e$ held fixed.

On any open physical set with $2n$ simple circle roots away from
$\pm1$ write $z_j=\exp(i k_j)$ with $0<k_1<\cdots<k_n<\pi$.
These functions are real analytic. An affine real relation among
the angles on an open subset would imply (2) in the splitting field
realized as germs of algebraic functions there. Thus $1,k_1,\ldots,k_n$
are linearly independent over the real constants as functions on
every such subset. In particular for each finite list of forbidden
nonzero integer vectors there is an open dense set of controls where
no listed angle sum is a multiple of $2\pi$. Rational choices are
possible for any such finite list. The countable union of the exact
resonance sets has measure zero. The next argument strengthens this
last assertion.

## Polynomial lower bounds for almost all controls

On any such open set, for almost every control tuple and every
$\sigma>n(n+1)-1$ there is a constant $c>0$ such that
$$
 \operatorname{dist}(a\cdot k,2\pi\mathbb Z)\ \ge\
 c\,\|a\|_\infty^{-\sigma}\qquad(0\ne a\in\mathbb Z^n).          \tag{3}
$$
The constant depends on the controls and exponent. No uniform
separation or optimal exponent is asserted.

Here are details of the measure estimate. Take a connected box
and put $f=(1,k_1,\dots,k_n)$. Over the field of fractions of real
analytic functions on the box, the span of all partial derivatives
of $f$ of orders 0 through $r$ has dimension at least
$\min(r+1,n+1)$. Otherwise the dimension would stop growing before
full rank. At the first stop the span is closed under all partial
derivatives by the product rule, so every full minor from derivatives
of any order vanishes identically. At an interior point a nonzero
constant vector would then annihilate all Taylor coefficients,
contradicting the independence just proved. Hence the derivatives
through order $n$ span at every point except a set of measure zero.
Here the zero set of a nonzero real analytic function is null, as
one sees by slicing a box in one coordinate, using its series
coefficients in that coordinate and inducting on the dimension.

Exhaust this full-rank locus by compact boxes. For unit vectors $b$
the sublevel volume of $|b\cdot f|<\delta$ in each such box is
$O(\delta^{1/n})$, uniformly for $0<\delta<1$. In fact at any
point and direction $b$ a pure directional derivative of order
$j\le n$ is bounded away from zero locally, by polarization of
the mixed partials. A finite product cover of the box and the
unit sphere suffices. When $j=0$ the small sublevel set is empty
there. Otherwise slice small convex balls parallel to the chosen
direction. On one slice where the sublevel set has length $l>0$,
choose $j+1$ of its points with mutual separation at least
$l/(3j)$ by successively deleting intervals around the chosen
points. The divided difference at them is $O_j(\delta/l^j)$
and equals the $j$th derivative at an intermediate point divided
by $j!$ by repeated Rolle. This bounds the length and proves
the volume estimate.

For $N\le\|a\|_\infty<2N$ only $O(N)$ integers $l$ can contribute
to $|a\cdot k-2\pi l|<N^{-\sigma}$. Normalize $(-2\pi l,a)$
to unit length. The exceptional volume for the whole shell is
$O(N^{n+1-(\sigma+1)/n})$. Summing over dyadic $N$ shows that
almost every point lies in only finitely many exceptional shells.
Remove the countably many exact relations and absorb those finite
shells in $c$. Take a countable sequence of exponents decreasing
to the threshold and a countable box cover to get (3). The smooth
invertible control changes and the additional free positive $\xi$
do not affect null sets. Nothing in (3) controls interacting shifts
of the crossing momenta.
