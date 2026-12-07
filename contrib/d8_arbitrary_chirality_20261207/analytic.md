# Pair-product separation on the two physical data controls

December 7, 2026. **[Proved at leading order.]** In the eight-state bond,
fix the periodic wall sector with $n\ge1$ interior bits per cell and use cell
momentum $k$. For each $n$ there are finite carrier parameters for
which generic sufficiently small positive fields on a single physical ray
$\chi=\beta u$ have simple Fermi points and distinct unordered sums of
their momenta modulo $2\pi$, including doubles. The number $F_n$ of
right-movers equals the number of left-movers and satisfies

$$
F_n\ \ge\ 2N_+(S_n)-n,\qquad
\liminf_{n\to\infty}\frac{F_n}{n}\ \ge\
\frac4\pi\arctan\!\bigl(\sinh(\pi/2)\bigr)-1 .
$$

Here $S_n=(K+K^{\mathsf T})/2$ for the factorial matrix below. For
each $n$, the proof excludes at most finitely many algebraic slopes
$\beta$. Every fixed positive transcendental slope works for all $n$,
for example $\pi/3$. Rational slopes arbitrarily close to one are
available for each fixed $n$. In this case $w,D,u$ may also be chosen
rational by the strict inequalities below. The walk amplitude, express gap
and available field interval can depend on $n$. The lower bound uses the
[shifted-transfer signature theorem](../d8_wall_band_20261204/shift/SIGNATURE.md).

## The physical transfer and the test at large field

Use $a=4$, $m=n+2$, $g=t$, $\lambda=t^5$, $U=t^{-30}$.
The on-site energy of the physical data letter $1$ is $\lambda^2g^2u$.
The single additional reversible bond transition is
$i\lambda^2g^2\chi\,|10\rangle\langle01|+\mathrm{h.c.}$.
Both conserve every wall position. In the zero-endpoint code the leading
quadratic symbol in units of $\lambda^2g^2=t^{12}$ is

$$
H(k)=e^{ik}T+e^{-ik}T^{\mathsf T}+uI+i\chi J,\qquad
J_{j,j+1}=1,\quad J_{j+1,j}=-1
$$

with other entries of $J$ zero. Here $T$ is the real, finite carrier
transfer of the repeated physical bond. Write $s=(w/(2a))^2$,
$E_{ii}=s^i$, $0\le i<n$. The ordered limits in the wall derivation give

$$
\lim_{D\to\infty}-\frac{(2a)^5D^{2m}}{w^2}T
 = A(s) = E C(s) E,\qquad C(s)=K+O_n(s),\qquad
K_{ij}=\frac{(2i+2j+4)!}{(2i+3)!(2j+1)!}.
$$

This holds for both the original bond and the unit express termination.
The transfer has exactly this orbital ordering in the basis where the
physical exchange gives $J$. All subsequent small-$s$ estimates
are at fixed $n$.
[Wall reduction and rail limits](../d8_wall_band_20261204/DERIVATION.md) ·
[Projected data exchange](../d8_wall_band_20261204/chirality/README.md) ·
[Unit termination](../d8_wall_band_20261204/SELECTOR.md)

Set $b=i\beta$ and $B(b)=I+bJ$. For a real invertible matrix $A$
in the transfer slot, use the phase polynomial

$$
P(z,u)=\det\!\bigl(z^2 A+zuB(b)+A^{\mathsf T}\bigr).
$$

Its roots include all zero-energy Fermi phases $z=e^{ik}$. Let
$\alpha_i(b)$ denote the eigenvalues of $B(b)^{-1}A$, assuming
for now that these eigenvalues are simple and $B(b)$ is invertible.
The eigenvalues of $B(b)^{-1}A^{\mathsf T}$ are $\alpha_i(-b)$
by transposition of $\det(xB(b)-A^{\mathsf T})$.
For $b=i\beta$ they are the complex conjugates of $\alpha_i(b)$.
As $u$ tends to positive infinity, the $2n$ roots split into

$$
z_i^{\rm large}=-\frac{u}{\alpha_i(b)}(1+o(1)),\qquad
z_i^{\rm small}=-\frac{\alpha_i(-b)}{u}(1+o(1)).
$$

Indeed, substituting $z=ux$ gives the nonzero limiting roots of
$\det(xA+B(b))$, and substituting $z=y/u$ gives the roots of
$\det(yB(b)+A^{\mathsf T})$. Each of these limiting roots is simple
and nonzero. Products of two large roots, one root of each size and
two small roots have respective orders $u^2,1,u^{-2}$. Thus it
suffices to separate the products within each of these three groups.
The large-field roots serve as an algebraic test. The Fermi crossings
will be counted at small positive $u$.

## Generalized eigenvalues of the hierarchical transfer

Define $F_l(b)=\det B_l(b)$, where $B_l(b)$ is the length-$l$
tridiagonal path block, and let $R_l(b)=F_{l-1}(b)/F_l(b)$ for
$l\ge1$. The continuants satisfy

$$
F_0=F_1=1,\qquad F_l=F_{l-1}+b^2F_{l-2}.
$$

Throughout the expansions take $F_l(b)\ne0$ for $1\le l\le n$.
Let $I_r=\{0,\dots,r-1\}$ and $M_r(s)=\det C(s)_{I_r,I_r}$,
with $M_0=1$. For $1\le r<n$ let $I'_r$ replace $r-1$ in
$I_r$ by $r$. Define

$$
\delta_r=
\frac{\det K_{I_r,I'_r}-\det K_{I'_r,I_r}}{\det K_{I_r,I_r}},
\qquad h_r(b)=b\,\delta_r R_{n-r}(b),\qquad h_0=h_n=0 .
$$

All the minors appearing here are positive. Removing the positive row
and column factorials leaves the moment matrix of the powers $x^{2i}$
for $x^4e^{-x}dx$ on the positive half-line. The ordered-variable
determinant integral has positive generalized Vandermonde factors, as
in the signature proof. Symmetry of that moment matrix gives

$$
\frac{\det K_{I_r,I'_r}}{\det K_{I'_r,I_r}}
=\frac{(2r+3)(2r+2)}{(2r+1)(2r)}>1.
$$

In particular every $\delta_r$ is nonzero.

Let $e_r$ be the elementary symmetric coefficients of the generalized
eigenvalues, with $e_0=1$. For $A=A(s)$, Cauchy–Binet gives

$$
e_r=\sum_{|I|=|L|=r}\det (B(b)^{-1})_{I,L}\,
   s^{\sum I+\sum L}\det C(s)_{L,I}.
$$

The least power of $s$ is $r(r-1)$, from $I=L=I_r$. Jacobi's
complementary minor identity gives $F_{n-r}/F_n$ for its inverse
minor. The only terms of relative order $s$ use $I_r,I'_r$ in
either order. In the order $I=I_r,L=I'_r$, the complementary
submatrix of $B(b)$ has first row $(b,0,\ldots,0)$ and trailing
determinant $F_{n-r-1}$. The complementary sign is negative, giving
the inverse minor $-bF_{n-r-1}/F_n$. Interchanging $I,L$ gives
$+bF_{n-r-1}/F_n$. Replacing $C(s)$ by $K$ in these relative
order-$s$ coefficients costs $O(s^2)$. Consequently

$$
e_r=s^{r(r-1)} M_r(s)\frac{F_{n-r}}{F_n}
              \bigl(1+s h_r(b)+O(s^2)\bigr).
$$

This also holds for $r=0,n$, where the mixed minors are absent.
The real $M_r(s)$ retain the $O(s)$ corrections to the rail kernel.

Put $p_j(s)=M_{j+1}(s)/M_j(s)$, with $p_j(0)>0$. The
characteristic polynomial with coefficients $(-1)^r e_r$, evaluated
at $x s^{2j}$, has summand orders $r(r-1)+2j(n-r)$.
The minimum occurs exactly at $r=j,j+1$. On dividing out this
common power, the limit is a nonzero constant times
$x^{n-j-1}\bigl(x-p_j(0)R_{n-j}(b)\bigr)$. Continuity of roots
on a small disk about the nonzero simple root yields one eigenvalue
of order $s^{2j}$, for each $0\le j<n$. These $n$ eigenvalues
are distinct for small positive $s$. In $e_r$ the product of the
largest $r$ in modulus accounts for all but a relative $O(s^2)$.
Taking consecutive quotients gives

$$
\alpha_j(b)=s^{2j}p_j(s)R_{n-j}(b)
 \bigl(1+s[h_{j+1}(b)-h_j(b)]+O(s^2)\bigr).
$$

The factors $p_j(s)$ and $R_{n-j}(i\beta)$ are real, and the
displayed relative order-$s$ correction is purely imaginary.

## Separating all the products

For $l\ge2$, the first positive $\beta$ with $F_l(i\beta)=0$
is $\beta_l=1/(2\cos(\pi/(l+1)))$. A diagonal unitary converts
$iJ_l$ to the real path adjacency up to sign, giving eigenvalues
$2\cos(q\pi/(l+1))$ for $1\le q\le l$. At $\beta_l$ the zero
is simple and every shorter $F_j$ is positive. Thus $R_l$ has
a pole where all shorter $R_j$ are finite and nonzero. In any
putative multiplicative relation, the pole for the largest index with
nonzero exponent proves that $R_2,\ldots,R_n$ are multiplicatively
independent modulo nonzero constants. The same argument for the largest
index in a linear relation proves that $R_1=1,R_2,\ldots,R_n$ are
linearly independent. These are identities of rational functions.

For a pair of small roots, the coefficient of the leading power of $s$
in the large-field test is proportional to $R_{n-i}R_{n-j}$, with
nonzero rational factor $p_i(0)p_j(0)$. For a pair of large roots it
is the reciprocal of such a product. Within each group the rational
functions are distinct for distinct unordered pairs $\{i,j\}$.
Multiplicative independence recovers the multiplicity at every index
above $1$, and the total count of two factors fixes the multiplicity
at $1$. This includes $i=j$.

For a small root $i$ times a large root $j$, the coefficient
is proportional to $R_{n-i}/R_{n-j}$. When $i\ne j$, independence
recovers the ordered pair, since the exponents sum to zero.
These rational functions also differ from constants. For the remaining
$i=j$ products the large-field test compares

$$
\frac{\alpha_j(-b)}{\alpha_j(b)}
=1-2s[h_{j+1}(b)-h_j(b)]+O(s^2).
$$

The functions $h_1,\ldots,h_{n-1}$ are linearly independent because
each is $b$ times a nonzero constant times a distinct $R_l$.
With $h_0=h_n=0$, their successive differences $h_{j+1}-h_j$
are pairwise distinct for $n\ge2$. For $n=1$ there is just one
mixed product. The imbalance of the two factorial minors therefore
separates the last possible leading-order collisions.

For fixed $n$, the poles, the zeros of the $F_l$, and accidental
equalities of the distinct rational functions just compared exclude
only finitely many real algebraic $\beta$. All their coefficients
are rational in $b=i\beta$ with the given factorial $K$. Fix an
allowed slope, then take $s>0$ sufficiently small. Different powers
of $s$ separate in magnitude, unequal leading coefficients at equal
powers separate by their difference, and the diagonal mixed products
separate at first order. The three product groups are then separately
simple in the large-field test.

## Finite physical transfers and simultaneous low-field crossings

For this finite $s$, all generalized eigenvalues used in the test
are simple and nonzero. The product inequalities are strict, so they
persist for the normalized finite rail transfer at sufficiently large
finite $D$. A common nonzero real scalar on the transfer multiplies
all $\alpha_j$ by that scalar and preserves the inequalities within
each group. They therefore hold for the actual $T$. At the same time
we may choose $s$ small and $D$ large enough to preserve at least
$N_+(S_n)$ positive directions of the normalized symmetric part.
Indeed, conjugating by $E^{-1}$ gives $C(s)+C(s)^{\mathsf T}$ in
the $D$-limit, and its positive directions are stable under sufficiently
small perturbations. The negative normalization of $T$ exchanges
the two signs.

On the same physical ray $\chi=\beta u$, the polynomial $P(z,u)$
with $A=T$ has distinct unordered root products for all sufficiently
large positive $u$, by the large-field test. To extend the conclusion
to small fields, let $\mathcal C(u)$ be the companion of
$P(z,u)/\det T$. The characteristic polynomial of
$\operatorname{Sym}^2\mathcal C(u)$ has roots $z_i z_j$ for
$i\le j$, as seen by triangularizing $\mathcal C(u)$. Its
discriminant is a polynomial in $u$, since the leading coefficient
$\det T\ne0$ is constant. The large-field test shows that this
polynomial is nonzero. Away from its finitely many zeros all $2n$
algebraic roots are simple and all unordered products are distinct.
The same witness makes the discriminant in $(u,\chi)$ a nonzero
polynomial after the physical carrier parameters have been fixed.

Put $C_0=T+T^{\mathsf T}$, and let $r=N_+(S_n)$. There are at
least $r$ negative directions of $C_0$. At $k=0,\pi$, the
physical symbols are respectively $C_0+uB(b)$ and $-C_0+uB(b)$.
For all sufficiently small positive $u$ the first has at least
$r$ negative eigenvalues and the second has at least $r$ positive
ones. Both endpoints are invertible after excluding finitely many
$u$, since $\det B(b)\ne0$. Their negative eigenvalue counts
differ in the required orientation by at least $2r-n$. This bound
allows either sign for the eigenvalues of $B(b)$, so the allowed
slopes can lie arbitrarily close to one. If $0<\beta\le1/2$,
$B(b)>0$, and congruence by $B(b)^{-1/2}$ shows that the
absolute endpoint difference is exactly the absolute signature of
$C_0$ at sufficiently small positive $u$. The kernel of the
unperturbed endpoint contributes a positive field shift at both ends.

Choose a small positive $u$ also avoiding the finite discriminant
set. Every unit-circle root is then a simple zero of the Hermitian
determinant in $k$. Nullity one and a nonzero band velocity follow
from the determinant derivative. The endpoint count forces at least
$2r-n$ such roots on each half of the circle. Over the full period
the negative index returns to its starting value, so the numbers of
positive and negative velocity crossings agree. The restriction of
the algebraic pair-product test to the crossing phases gives distinct
momentum sums modulo $2\pi$. The regular endpoints, simple crossings
and finite strict product gaps persist on an open neighborhood of
the chosen $(u,\chi)$. The smallest such gaps and the allowed
neighborhood can depend on $n$.

With unit termination $D$ can also exceed the finite threshold in
the scalar wall-selector inequality. Its chemical potential then
selects the target spacing at order $t^{10}$ under the hypotheses
of the selector proof. Both data controls enter at order $t^{12}$.
On a sufficiently long compatible finite ring the allowed $t$ can
depend on ring length. Uniform thermodynamic selection and matching
the higher-order interactions to a compact unitary CFT with a specified
Virasoro central charge remain open.

## A constructive rational slope close to one

**[Proved.]** For every $n$ and every positive integer $Q$ one can choose
$1<\chi/u<1+1/Q$ by testing at most $L_n+1$ explicit rational numbers, where

$$
L_n=1+\binom{n+1}{2}+4n(4n-2)\binom n2 .
$$

For the leading coefficient of $\alpha_i$, put $A_i=p_i(0)R_{n-i}(i\beta)$.
Exclude $\beta=0$ and the zeros of the path determinants $F_l(i\beta)$.
This accounts for at most $1+\sum_{l=1}^n l$ slopes and makes every $A_i$
finite and nonzero. The powers of $s$ already separate terms of different
orders. The table lists the comparisons within each order.

| Quantities compared | Groups | Maximum group size |
|---|---:|---:|
| $A_iA_j$ for $i\le j$ at fixed $i+j$ | $2n-1$ | $n$ |
| $A_i/A_j$ for $i\ne j$ at fixed $i-j$ | $2n-2$ | $n$ |
| $(h_{j+1}-h_j)/(i\beta)$ | $1$ | $n$ |

Large-large products use the reciprocals of the first row. Each equality
between two entries of a group has a nonzero numerator by the independence
proof above. Clearing denominators uses at most four path factors of degree
at most $n$ in each term, also for a difference of four $R_l$ in the last
row. The degree is at most $4n$. Bounding the number of equations in each
group by $\binom n2$ now gives $L_n$.

Try $\beta_j=1+1/(Q+j)$ for $1\le j\le L_n+1$ and take the first passing
the displayed tests. They use rational arithmetic, because $F_l(i\beta)$
is an integer polynomial in $\beta^2$. At least one candidate passes.
Its denominator is at most $Q+L_n+1$. For example, $Q=99$ yields the first
candidate $101/100$ at $n=2,8,18,32$. These tests concern the two weak
coefficients in the extensive Hamiltonian. The existing carrier and
wall energy hierarchies still enter the leading-band construction.
[Exact slope search](rational_slope.py)
