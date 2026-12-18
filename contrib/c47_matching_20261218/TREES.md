# Integrating the positive-energy modes directly

**[Proved]** The estimates here apply to the enlarged representation in
[CELL](CELL.md). The [restriction to the exact physical space](VALID.md)
is a second step. Only auxiliary modes are integrated. No decay or
smallness property of a logical covariance is used.

## Coefficients and exact meaning

At a vertex $X$ use the normal-ordered expansion with coefficients
$c_{XI}$, $d_I$ total fields and $l=|X|$. Put

$$
 w(U)=\sup_x\sum_{X\ni x} e^{4l}(1+122l)^4
                   \sum_I |c_{XI}|4^{d_I}.
$$

In the tree estimates keep the whole connected union $Y$ of input
supports, even if some of those sites lose every external field.
For output use absolute coefficient measures with weight
$4^{d_{\rm ext}} e^{4|Y|+\kappa_t\operatorname{diam}_t}$,
$\kappa_t=1/10$, circular time diameter. Sum over $Y$ containing a
given site, integrate relative vertex times and take the supremum in
the site. This is a density norm, with one time fixed by translation
or, equivalently, all times integrated and divided by $\beta$.
The diameter may include **all** vertices. We also give the bound with
a marked external field at a fixed spacetime coordinate. Marking every
possible field at its root vertex dominates this convention. The scalar
uses the density norm. A scalar without auxiliary legs passes through
at first order. This convention retains more information than the
nonconstant output at field weight two in the original question.

Use the normalized ordinary thermal expectation for the free auxiliary
Hamiltonian and leave the logical variables exterior. Define

$$
 W_\beta(U)=\log\left\langle
    \exp_\wedge\left(-\int_0^\beta U(t)\,dt\right)
             \right\rangle_{\rm aux}.
$$

This is the connected, time-ordered action with Wick contractions of
auxiliary fields only. At a vertex keep the original normal order,
so an on-vertex occupation gives the Fermi factor. One may give equal
times a fixed order without translating any time across the seam.
Coincidences between distinct vertices have measure zero. The
identities below are first formal in the input and then absolutely
convergent. In finite volume the Duhamel series followed by auxiliary
Wick contraction and logical time ordering is the ordinary operator
trace. Indeed the logical algebra has zero free evolution at this
stage. Its trace can be evaluated on the ordered products with either
number parity projector, without dividing by any parity-twisted
partition function. Each logical creation or annihilation has norm
one. Thus the absolute coefficient sum controls that final linear
functional up to the finite logical dimension. At finite $\beta,M$
absolute convergence of the connected action implies convergence of
its exterior exponential by submultiplicativity. Equality follows by
the Duhamel coefficients. Equivalently this is a construction by
integrated, time-labelled monomials with the normal-order prescription
kept through the final evaluation. A purely logical interaction
factors out of the auxiliary average as its exterior exponential.

## A determinant bound with the thermal seam

For a mode of energy $E\ge g=1/5$ the forward contraction over
$0<r<\beta$ has magnitude $e^{-Er}/(1+e^{-\beta E})$.
The other direction traverses the remaining arc. For a normal-ordered
self-contraction take the forward length $\beta$. Contractions are
diagonal in cell and species. Consider multiplying every contraction
between vertices $i,j$ by the corresponding entry of a positive
semidefinite Gram matrix with diagonal one. Every remaining Wick
determinant, including every square minor, has modulus at most one.
Indeed tensor the one-particle space by unit vectors realizing this
Gram matrix and replicate the diagonal energy on that factor. Wick's
rule expresses the minor, up to sign, as a normalized thermal trace
of a time-ordered product of norm-one fields, at the prescribed order
even for ties. Between the fields are heat factors $e^{-sH_m}$ with
$s\ge0$, $\sum s=\beta$. Schatten Hölder with exponents $\beta/s$
(and operator norm at zero) bounds this trace by the free trace before
normalization. The same vacuum bound follows by taking the limit.
No species factor enters this estimate.

## The tree sum

At order $p$ attach a variable $u_{ij}$ to contractions between distinct
vertices. The connected part is the sum over labelled trees of one
derivative in $u_{ij}$ per edge, evaluated with
$u_{ij}=\min_{e\in\mathrm{path}(i,j)} s_e$ and integrated in independent
$s_e\in[0,1]$. Self entries are one. For completeness, expand first
into scalar monomials of the $u$'s. Distinguish each parallel edge.
The derivative chooses the edges of a spanning tree of a connected
monomial. Its integral is the probability of choosing that particular
tree by descending independent uniform edge weights, keeping edges
that join different components. Every unchosen edge must be below
the minimum on its chosen path. These probabilities sum to one,
while disconnected monomials give zero. The exponential formula
identifies connected diagrams with the logarithm since whole vertices
are even. The path-minimum matrix is positive semidefinite by
integrating the equivalence matrices of the threshold forest from zero
to one. Thus the preceding minor bound applies **after** differentiation.

A derivative chooses two endpoints, one creation and one annihilation,
and leaves a Wick minor. At a vertex of tree degree $d_i$ with $m_i$
auxiliary fields, the number of assignments is at most
$(m_i)_{d_i}\le 2^{m_i}d_i!$. This already allows both directions.
The external degree has field weight four and the auxiliary assignments
use at most two per field. Root at a vertex containing the fixed site
or the marked field. Once a parent endpoint is assigned, its covariance
fixes the attached child cell, so the child sum uses exactly the
incidence norm. There is no free sum over species on a covariance.
The total spatial weight is at most the product of vertex weights.
The sum of tree arc distances dominates the circular diameter.
Reserve $\rho=1/20$ of exponential decay on each tree edge. Each leaf
time integral, including its share of the diameter weight and the
reserve, costs at most

$$
 \int_0^\beta e^{-(g-\kappa_t-\rho)s}\,ds\le20 .
$$

The root time is fixed. At $p\ge2$ the sum including the $p$ root
choices and the Taylor denominator is bounded by

$$
 \frac1{(p-1)!}\sum_{\mathcal T}\prod_i d_i!
    =\frac1{p-1}\binom{3p-3}{p-2}\le 8^{p-1}.
$$

Indeed the Prüfer multiplicities are $d_i-1$, summing to $p-2$.
After multiplying by the factorials the generating series for one
multiplicity is $(1-z)^{-2}$. The extra field mark costs at most
$122l$ at the root. This proves the degree-$p$ bound

$$
 \|W_{\beta,p}(U)\|\le 160^{p-1} w(U)^p,\qquad p\ge1.             \tag{1}
$$

Here the norm can be either of the two output norms above. The
derivation leaves at least three powers of $1+122l$ unused per
vertex. Sums over separately specified types are bounded by expanding
the right side with $w(U)$ replaced by the sum of the type weights.
All estimates are independent of $M,\beta$. The infinite-time version
uses one-sided exponential integrals. In the application
$w(\widetilde O)\le e^{-120}\|O\|_{768}$, also for a logical extension,
by [CELL (3)](CELL.md). At (2) there, even a sum of four such budgets
from $B,R$ has $160w<1/4$. The action difference on adding
$\widetilde R$ is bounded by
$w(\widetilde R)/(1-160w)^2\le2w(\widetilde R)$
in each norm by the marked series. In particular this verifies the
$4r_\lambda$ estimate for the C47 application, including ample room
for the scalar. This derivation uses the additional spatial weight in
C47 and makes no claim about optimal constants for arbitrary inputs.

## The thermal baseline and the extra power of leakage

For any locally reducing reference write its enlarged interaction as
a logical extension plus $K$ annihilating the auxiliary vacuum from
both sides on each support. In its normal expansion every term of $K$
has an auxiliary creator and annihilator. Pure creation terms, including
the constant in the auxiliary algebra, are ruled out by applying it
to arbitrary logical states and the auxiliary vacuum. The adjoint
argument excludes pure annihilation. Suppose $O$ has zero compression
on the auxiliary vacuum, so each term of $O$ has at least one auxiliary
leg. Consider contributions with only $K$ or with $K$ and just one $O$.
Every vertex then has an annihilator, or every vertex has a creator.
On the line the earliest annihilator in the first case or the latest
creator in the second has no possible partner. These contributions
vanish, also for scalars.

At finite $\beta$ the following stronger bound holds in either norm,

$$
 \|W_\beta(K+O)\|
 \le C\left[(w(K)+w(O))e^{-\beta/80}+w(O)^2\right] .            \tag{2}
$$

For terms with at least two $O$ vertices use (1) with two marked inputs.
For the others, if the sum of the circular distances of the tree
edges is at least $\beta/4$, use the reserved factor
$e^{-\rho\beta/4}$. Otherwise the vertex times fit in an arc of length
at most $\beta/4$ by the connected union of the short arcs of the
tree. Place the cut outside this arc. Auxiliary parity is even at every
vertex, so this does not change an absolute estimate. In the first
case above a chosen annihilator at the earliest vertex must contract
across the long arc, including the same-vertex case. In the second case
use a creator at the latest vertex. If this is a tree line, its forward
length exceeds or equals $3\beta/4$ and the reserved decay suffices.
If in the minor, expand along this row or column. Each entry costs at
most $e^{-3g\beta/4}$ and the smaller determinant is bounded by one.
The total number of choices is at most $\sum_i122l_i$, absorbed by
the unused factors (or a polynomial in $p$ in the convergent sum).
This proves (2) even at $p=1$. In particular the thermal $K$ baseline
is exponentially small at the **kernel** level.

For C47 split the physical $R_X$ by local pinching into its code and
complement diagonal blocks $R_{d,X}$ and the off-diagonal $R_{o,X}$.
Take $H'_{\rm log}$ to be the code compression of $B+R_d$.
Use $K=\widetilde B+\widetilde R_d-H'_{\rm log}$ and
$O=\widetilde R_o$. Then $w(O)\le e^{-120}r_\lambda$ and
$w(K)\le 2e^{-120}(b_\lambda+r_\lambda)$.
Beyond the instantaneous logical correction of size $O(r_\lambda)$
the zero-temperature action costs $O(r_\lambda^2)$.
Since $r_\lambda=C_{768}|\lambda|^3$, this last bound is of order
$|\lambda|^6$ per physical time, with a fixed large constant.

## Comparison with the periodized line action

One can also compare the entire finite-temperature action to the
infinite-time action on the **same spatial ring**. Periodize relative
times, keeping the equal-time convention. Every vertex has even
logical and even auxiliary degree, so shifting a whole vertex by
$\beta$ produces no antiperiodic sign. In the two output norms

$$
 \|W_\beta(U)-{\rm per}_\beta W_\infty(U)\|\le C w(U)e^{-\beta/80}. \tag{3}
$$

Use the same tree parameters on either side. In the line integral
the part with total absolute tree length at least $\beta/4$ is
exponentially small by the reserve. In the circle integral discard
the corresponding long circular trees. The remaining domains are
identified bijectively by lifting edges through their unique short
displacements from the root. Every pair then has time difference
at most $\beta/4$. After choosing the common cut, a covariance differs
from its vacuum value by at most $e^{-3g\beta/4}$, and on a tree line
the difference is bounded by $e^{-g\beta/2}e^{-g|s|}$ at displacement
$s$. This also follows for the reverse direction by using
$\beta-|s|\ge\beta/2+|s|$. Telescope the tree lines and integrate
as before (a factor two per leaf suffices for absolute rather than
oriented line bounds and can be absorbed by the strict smallness).

For a minor of size $N$ the difference costs at most
$C N^2 e^{-3g\beta/4}$. To verify this, expand in changed rows and
columns around the vacuum matrix. With $d=e^{-3g\beta/4}$ the sum is
bounded by $\sum_{j\ge1}\binom Nj^2 j!d^j\le e^{N^2d}-1$ using
unchanged minors of norm at most one. For $N^2d>1$ simply bound the
two determinants by two. The quadratic marking cost is covered by
the remaining vertex weights and polynomial factors in $p$.
This proves (3). Diameter weights also give any fixed time moment
after a decrease in the exponential rate, and field-degree moments
after reducing the field weight.
