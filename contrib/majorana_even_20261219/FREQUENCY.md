# A local frequency rotation with explicit radius estimates

**[Proved.]** Use Hermitian translation sums on a spin
ring. Write $\|\Phi\|_q$ for a bound on an interaction
decomposition, summing the norms per translate weighted
by $(1+l)^q$ for terms of interval length $l$. We use
nonnegative integer $q$ only. In particular the extensive
operator norm is at most $J\|\Phi\|_0$. Constants can
depend on $q$ and fixed densities.

Take $Y=X+t A$, $W,Z$ fixed Hermitian finite-range
translation sums, with all densities uniformly bounded.
The estimates do not require parity or quadraticity.
For a real even smooth cutoff $b$ equal to one on
$[-1/2,1/2]$, between zero and one, supported in
$[-1,1]$, take $0<\rho<1$ and set
$$
 \begin{aligned}
 W_<&=b({\rm ad}_Y/\rho)W,\qquad {\rm ad}_Y F=[Y,F],\\
 S&=g_\rho({\rm ad}_Y)W,\qquad
 g_\rho(x)={1-b(x/\rho)\over x},\qquad g_\rho(0)=0,\\
 Z_{\rho,Y}&=Z+\tfrac12[S,W+W_<].
 \end{aligned}
$$
$S$ is anti-Hermitian. On every ring
$$
 e^{t S}(Y+t W+t^2 Z)e^{-t S}
   =Y+t W_<+t^2 Z_{\rho,Y}+R,\qquad
                    \|R\|\le C J |t|^3\rho^{-4}.              \tag{12}
$$
Use the same symbols on the infinite chain for the
interaction decompositions. Then
$$
 \begin{aligned}
  \|W_<\|_q&\le C_q\rho^{-q},&
  \|S\|_q&\le C_q\rho^{-1-q},\\
  \|Z_{\rho,Y}\|_q&\le C_q\rho^{-2-q},&
  \|Z_{\rho,Y}-Z_{\rho,X}\|_0&\le C |t|\rho^{-4}.
 \end{aligned}                                                  \tag{13}
$$
They can be chosen identically in bulk and on rings
until the interval constructions approach the ring
size. More precisely, for a commutator use the total
input lengths as an upper bound on support length, even
when the union is shorter. Terms of total length at
least $J/4$ can be ignored in either $Z$ decomposition
at cost $C_q J^{-q}\rho^{-2-q}$ per cell. All the
others then agree exactly.

## Local estimates

Write a filter as an integral of the Heisenberg evolution
$\tau_y(O)=e^{iyY}O e^{-iyY}$ against its Fourier kernel,
using the convention $f(x)=\int \widehat f(y)e^{iyx}dy$.
The kernels for $b$ and $g_1$ have all absolute moments
finite. For $g_1$ this follows by repeated integrations
by parts away from zero frequency in the transform, since
all positive derivatives are integrable. Near zero use
oddness and the bounded integral of $\sin u/u$ over any
positive interval, by one integration by parts above one.
Equivalently one may first use symmetric finite cutoffs
for the Fourier integral and pass to the limit. Scaling
costs $\rho^{-q}$ for moment $q$ of the low filter
and $\rho^{-1-q}$ for the generator.

For clarity, a fixed local density evolved for time $y$
can be decomposed into intervals about its centre with
weighted norm at most $C_q(1+|y|)^q$. Here are details
that also give the parameter dependence used below.
For a local initial observable and a distant bond the
commutator norm is bounded by $C e^{v|y|-c d}$ where
$d$ is the distance. To see this, differentiate the
commutator of an evolved probe on a set $I$ with the
distant bond. By Jacobi the terms from generator bonds
meeting $I$ give a homogeneous commutator rotation and
a sum bounded by twice the probe norm times the
commutators of those evolved bonds with the distant
one. Remove the rotation by variation of constants and
iterate over overlapping bond paths. Paths of length $m$
have at most $C^m$ choices for bounded initial support,
time factor $|y|^m/m!$ and need $m\ge c' d-O(1)$ to
reach the target. Summing with a fixed exponential
path weight proves the bound. A generator of any fixed
finite range has the same proof with different constants.

Telescope the evolution restricted to balls, starting
with radius $R=C(1+|y|)$ for a sufficiently large $C$.
The first term has bounded norm, and each added shell
has norm $O(e^{-c' l})$ at radius $l\ge R$, by Duhamel
on the added boundary and the commutator estimate just
proved. On a ring use the full ring upon reaching it.
One may label that last term with a larger length. This
proves the weighted estimate, including agreement below
the wrapping scale. It also holds for the derivative
with respect to the coefficient of $A$, with bound
$C_q(1+|y|)^{q+2}$. Indeed split the Duhamel derivative
over the inserted $A$ bonds at time $z$ between zero
and $y$. Inside distance $R$ use norm bounds on the
commutators, costing $O(R)$ per time. Outside use
the exponential estimate. For the shell differences
beyond $R$ one needs the same decay after differentiation.
For insertions beyond $l/3$ use the exponential bound
on their commutator with the initial evolved probe in
both balls. For closer insertions first replace the
inner evolution by its restriction to radius $l/2$,
at exponential error. In the outer evolution the
commutator is now supported within this smaller ball.
The same path estimate from this support to the boundary
has at most a factor $O(l)$ for its initial size.
Increasing $C$ absorbs the factors from the inserted
bonds and time integral. This proves the derivative
estimate uniformly in the intervening parameter.

For two decompositions, an overlapping pair of lengths
$l,m$ has at most $l+m$ relative shifts, norm cost at
most twice the product and support length at most $l+m$.
Hence
$$
 \|[F,G]\|_q\le C_q(\|F\|_{q+1}\|G\|_0+
                            \|F\|_0\|G\|_{q+1}).
$$
Apply this to the filter bounds, and their derivatives
which cost two extra powers of $\rho^{-1}$. This gives
(13), including the total length version. In the exponential
expansion use $[S,Y]=-W+W_<$ once. The second-order
term is exactly $Z_{\rho,Y}$. The integral remainder
uses unitary conjugations of the double commutators of
$S$ with $W,W_<$ and of $[S,Z]$, costing at most
$C J\rho^{-4}$ before the cubic prefactor. This proves
(12) without requiring a small extensive generator.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
