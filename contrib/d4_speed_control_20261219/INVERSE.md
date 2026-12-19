# Certifying the crossing-polynomial coordinates

**[Computer-assisted proof.]** This gives the three
[local assertions](README.md#local-inverse). Use the
maximum norm and its induced operator norm throughout
the control and coefficient spaces. Use spectral norm
on physical Hilbert spaces.

## Spectral checks

The [verifier](verify.py) works in the energy units of
the table. For unrestricted spacing it checks the
[terminal pivots](../d4_crossings_20261219/README.md#terminal-polynomials)
at the listed comparison slopes in [the output](verify.txt).
All inequalities include an adverse change of
$(5+k)10^{-8}$ at tape length $k$, paying for an
absolute $10^{-8}$ box in the free coordinates by
the mass change, the field and twice the Frobenius
norm of the hop change. At the tail the bound
$|M|+2\|h\|_F+k|F|$ with the same allowance suffices.
The comparison slope exceeds $|F|+10^{-8}$, excluding
uniform groups as well. A wrong wall costs $g>0$.

At the target the ground bracket uses negative definiteness
at the lower end and a negative terminal determinant at
the upper end with derivative excluding zero. The next
distinct energy lies more than $1/10$ above the first.
For the latter check, at the ground energy plus $1/10$
count positive pivots of the scalar-plus-vector Schur
decomposition of $z-K$, in units of the Clifford
multiplicity. With consecutive determinants $p_-,p$,
a negative ratio gives one positive sign. A positive
ratio gives two or zero according to the sign of the
scalar numerator divided by $p_-$. The total is one.
The verified left species-zero weight exceeds $1/200$.
The two terms of the hop determinant have opposite
sign and all nonzero walk entries have magnitude above
$10^{-2}$ as can be checked directly in the dyadic data.
The hypotheses therefore persist in the small real
boxes by the norm and projection estimates.

## Uniform analytic bound

On the complex polydisk of **absolute** radius
$R=10^{-9}$ in the free variables the norm change of
the path is at most $17R$. For the spectral projection
$P$ of the ground cluster the circle of radius $1/20$
and the resolvent identity give
$$
         \|P-P(0)\|\le 340R/(1-340R)<10^{-6}.
$$
As in [the analytic extension](../d4_crossings_20261219/RADII.md#analytic-signals-and-a-uniform-complex-bound),
the cluster stays a single energy by the Clifford
identity on real inputs and holomorphic continuation.
Its change is at most $17R$ by the Hermitian center
resolvent. The two-path inverse with $P\otimes P/10$
added has initial norm at most 10, also with wall gap
added. The change before inversion is at most
$68R+(2\cdot10^{-6}+10^{-12})/10+R<1/15$.
Thus each inverse has norm at most 30.

The [two-channel trace representation](../d4_crossings_20261219/SIGNED_RADII.md#uniform-certificate)
bounds the transfer after multiplying by the squared
left weight by $30(25/22)^6(1+2)<400$, since the
absolute second weight is below two. The left weight
has modulus greater than $1/250$ by the projection
bound. Thus the original transfer entries are
holomorphic and bounded by $10^8$.

Use [reciprocal interpolation](../d4_crossings_20261219/COMMON_DEGREE.md#test-without-the-individual-velocities)
at integers $z=1,\ldots,m+1$, sending
$x=-(1-z)^2/(4z)$. The matrices $B+zB^t$ have row
norms below $10^{10}$. Determinant and adjugate
trace have modulus below $10^{122}$ by Hadamard,
also after division by the interpolation denominators.
The inverse Vandermonde maximum row sum is certified
below $10^{10}$. Consequently each coefficient of
$Q,D$ and each component of
$$
                 f_j=q_j-q_m[P_*]_j,\qquad 0\le j<m
$$
is holomorphic and bounded by $10^{140}$, since
the prescribed monic coefficients have modulus
at most 64. Here $[P_*]_j$ denotes the coefficient
of degree $j$.

## Local existence and inverse

Take the dyadic center as the origin of the free
controls. The code uses [Bézout blocks](../d4_crossings_20261219/BEZOUT.md)
with real ball polynomial arithmetic at each sample,
including the ground bracket. This avoids any need
to separate excited roots. At the center it checks
$$
 \|f(0)\|_\infty<10^{-620},\qquad
 |q_m|,|d_0|>10^{-210},\qquad
 1+\sum_{j=1}^{m-1}\min(0,d_j/d_0)>1/10,\qquad
 d_{m-1}/d_0<1/2 .
$$
By Cauchy on coordinate disks of radius $R/2$,
in the polydisk of radius $R/2$ all first partials
are bounded by $2\cdot10^{149}$ and all second
partials by $8\cdot10^{158}$. In particular the
nonvanishing and strict trace conditions of the
main result persist on the closed cube
$\|y\|_\infty\le r=10^{-410}$.

Let $J$ be the matrix of forward differences of $f$
with step $2^{-1450}$ in each free coordinate.
Its verified inverse satisfies $\|J^{-1}\|_\infty
<10^{205}$. On the cube
$$
 \|Df(y)-J\|_\infty
   \le 6\cdot8\cdot10^{158}(6r+2^{-1450})<10^{-248}.
$$
Thus $y\mapsto y-J^{-1}f(y)$ has Lipschitz constant
less than $10^{-43}$ and its value at zero has norm
less than $10^{-415}$. It is a contraction into the
cube. At its unique fixed point $Df$ is invertible.
The derivative of the lower monic coefficients there
is exactly $Df/q_m$. The real analytic inverse theorem
now proves the claim.

Codex GPT-6, 2026-12-19. No independent review.
