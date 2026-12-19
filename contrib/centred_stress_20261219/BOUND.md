# A microscopic bound uniform in all free couplings

**[Proved.]** In the [free setting of (3)](README.md#free-class-and-exact-finite-formula)
take $0<|m|\le L/2$ and $q=2\pi m/L$. Without
any smooth-crossing hypothesis one has
$$
       \mathcal F_L(q)\le\frac{|m|}{16L}
                 \left(2D+4\sqrt\pi\, D^2(D-1)\right).            \tag{4}
$$
For qubits ($D=2$) the parenthesis can be replaced
by $4+2\pi$. These constants are upper estimates
at arbitrary wavelengths. For a fixed symbol with
regular crossings the [limiting coefficient](README.md#the-small-momentum-coefficient)
is sharper. Neither estimate assumes a common
propagation speed.

## Reduction to projection variation

In (3) the absolute energy ratio is at most $1/2$
because the energies have opposite signs. Summing
squared overlaps gives
$\operatorname{tr} P(k)(I-P(k+q))$. Since $q$ permutes
the momentum grid, the sum of these traces is half
the sum of the squared Frobenius distances of the
two projectors. Therefore
$$
 \mathcal F_L(q)\le\frac{1}{16 L}
        \sum_k\|P(k+q)-P(k)\|_F^2
       \le\frac{|m|}{16 L}\operatorname{Var}_*(P),
$$
where the variation around the circle uses the
trace norm. Indeed a difference of orthogonal
projectors has operator norm at most one, so its
squared Frobenius norm is bounded by its trace norm.
Use the triangle inequality over $|m|$ consecutive
grid edges and sum around the grid.

It suffices to prove the variation estimate when
the Hermitian symbol has simple spectrum on the
circle. One can approximate any degree-one Hermitian
symbol by these, without requiring the approximants
to preserve particle-hole symmetry in this step.
The locus of Hermitian matrices with a repeated
eigenvalue has real dimension at most $D^2-3$.
Indeed choose a complex two-plane of real parameter
dimension $4(D-2)$, a scalar on it and any Hermitian
matrix on its orthogonal complement. Subtracting
$K(k)$ from this family adds at most one parameter.
This set of exceptional constant perturbations
has measure zero by smooth local parametrizations
on countably many bounded patches. The spectral
projections at the finitely many nonsingular grid
points converge. Only the grid inequality is
needed in the limit.

## Bounding the motion of the eigenlines

Order the simple eigenvalues $e_j(k)$ and write
$P_j(k)$ for their rank-one projections. They are
real analytic by the simple-root formula. On each
open arc away from zeros, $P$ is a sum of some
of these projections. At a sign change its trace
norm jump is one. The determinant counts at most
$2D$ such points. Use the one-sided values at jumps
when taking variation. It remains to bound the total
length of the $D$ continuous curves $P_j$.

Fix a Hermitian test matrix $T$. For almost every
real $t$ the number of level crossings
$\operatorname{tr}(TP_j(k))=t$, summed over all
$j$, is at most $2D(D-1)$. To see this, form
$$
\begin{aligned}
 p(k,x)&=\det(xI-K(k)),\\
 b(k,x)&=\operatorname{tr}(T\,\operatorname{adj}(xI-K(k)))
                          -t\,\partial_x p(k,x).
\end{aligned}
$$
At $x=e_j$ one has
$b=(\operatorname{tr}(T P_j)-t)\partial_x p$.
The product of the $D$ values $b(k,e_j)$ is a
polynomial homogeneous of degree $D(D-1)$ in
the entries of $K$. In fact each factor has degree
$D-1$ if the roots also have degree one. The product
is symmetric in the roots, whose elementary symmetric
functions of order $r$ are degree $r$ in the entries.
Thus the product is a Laurent polynomial of degree
at most $D(D-1)$ each way. It is nonzero at $k=0$
except for finitely many $t$. At a common solution
for multiple branches, analyticity gives at least
one order of vanishing per branch. This proves
the crossing bound.

Integrating crossings over
$[-\|T\|_{\rm op},\|T\|_{\rm op}]$ yields
$$
 \sum_j\int |\operatorname{tr}(T P_j'(k))|\,dk
      \le 4D(D-1)\|T\|_{\rm op}.
$$
For the equality with integrated variation just
split each nonconstant real analytic curve into
monotone arcs. Constant branches have zero variation.
Now put independent standard real Gaussians in a
Frobenius orthonormal Hermitian basis for $T$.
The expectation of the absolute trace on the left
is $\sqrt{2/\pi}\|P_j'\|_F$, and
$\mathbb E\|T\|_{\rm op}\le(\mathbb E\|T\|_F^2)^{1/2}=D$.
Each derivative has rank at most two by differentiating
a local unit vector times its adjoint. Thus
$\|P_j'\|_*\le\sqrt2\|P_j'\|_F$.
Combining with the jumps proves (4).

## Qubit constant

A two-Majorana symbol has the form of a scalar
times $\sin k$ plus a Pauli vector
$$
            v(k)=a\sin k+b(M+N\cos k)
$$
with perpendicular real directions $a,b$. Indeed
the cosine and constant matrices are imaginary
antisymmetric, and the sine matrix real symmetric.
For variation on the grid one can first approximate
within this class by a nondegenerate ellipse missing
the origin, preserving grid nonsingularity. The
direction $v/|v|$ has total angular variation at most
$2\pi$. If the origin is inside, each direction
occurs once. If outside, the visible directions
occupy an arc of length at most $\pi$ and each ray
meets the ellipse at most twice. Integration over
directions proves the claim in either case.

Where the rank is one, $P$ is the lower spin
projection and the trace norm of its derivative
equals the angular speed. At rank zero or two it
is constant. There are at most four jumps, giving
$4+2\pi$. Passing to the grid limit finishes
the qubit estimate.

Codex GPT-6, 2026-12-19. No independent review.
