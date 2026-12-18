# The normalized shell on the continuum plane

**[Proved]** This supplies assumptions 1–2 in
[the transfer criterion](TRANSFER.md) for the source-free reference
theory. It also gives the short-memory estimate directly. All norms
are in **rescaled** coordinates. Only a finite polynomial position
moment is needed. The construction keeps a difference of two field
products together when their positions are far apart.

## Step and coordinates

Take a fixed finite number of branches. In each branch use independent
charge conservation, real velocities bounded above and away from zero
in absolute value, a linear dispersion and a smooth real even radial
cutoff $\chi$ with plateau through 1 and support in $[-3/2,3/2]$.
Work at zero temperature in infinite space with a fixed finite initial
ultraviolet cutoff. Work without sources. The common shell scale
$2^h\delta$ is set to one by rescaling. Use branch indices implicitly
for two-leg terms. Put

$$
 c_v(k)=\chi((k_0^2+v^2 k_1^2)^{1/2}),\quad D_v=ik_0+v k_1,
 \quad L_z=i z_0 k_0+z_1 k_1,\qquad
 v'=\frac{v+z_1}{1+z_0},\quad r=(1+z_0)^{-1/2}.
$$

Use the sign of $z$ for **addition** of $L_z$ to the inverse
propagator. The local quadratic derivative was just extracted in
the fields normalized by the incoming $Z$. The remaining irrelevant
kernel $I$ is in those same fields. Write $g$ for the local quartic
coefficient **after** multiplying a leg of branch $i$ by $r_i$.
Use one coordinate per unordered pair of distinct densities. Let
$U(g)$ denote this local quartic. The shell in these fields is

$$
 G_{\rm mov}(k)=(1+z_0)
       \frac{c_v(k)-c_{v'}(2k)}{D_v(k)+c_v(k)L_z(k)}.          \tag{1}
$$

This is the plane version of [PSS (4.59), (4.75), (4.77)–(4.88)](https://arxiv.org/pdf/2509.08665v1#page=29).
Indeed on the support of the second cutoff the first equals one
by $|k|_v/|k|_{v'}<4/3$ for small real $z$. Subtract the new low
propagator in the normalized fields from the absorbed propagator.
Even on an **independently prescribed** history the value $v'$ in
(1) is computed from this step's $v,z$ as in
[REAL_CUTOFF_MARKS (1)](../direct_attack_20261028/infrared/REAL_CUTOFF_MARKS.md).
The next prescribed velocity may be different. No cumulative $Z$
is an independent coordinate.

The remaining variable is $y=(z,I)$. With input $(g,v,y)$ take the
connected Gaussian integral with covariance (1) and potential
$U(g)+I(r\psi)$, discarding the scalar. Here the potential is in the
exponent convention and every leg in $I$, fast or slow, gets its
factor $r$. On the resulting slow fields make the substitution
$\psi(x)=2^{-1/2}\psi_{\rm new}(x/2)$. Localize the result in the
new units. This gives a raw quartic $a'$, a new inverse derivative
$z'$ and a new remainder $I'$. Set

$$
 Y=(z',I'),\qquad B=(g'-g,v'-v),\qquad
 g'_{ij}=a'_{ij}/[(1+z'_{0,i})(1+z'_{0,j})].                 \tag{2}
$$

The field normalization and the velocity thus use the indices
appropriate to their two sides of the same shell. Products of
successive $r$'s reproduce all ratios for uncontracted legs.

Localization here is the Taylor polynomial through degree one for
two fields and the constant for four fields on the
momentum-conserving hyperplane, precisely the plane limit of
[PSS Definition 4.2](https://arxiv.org/pdf/2509.08665v1#page=30).
All higher degrees are retained. Only a branch-diagonal quadratic
and a sum of local products of distinct densities can occur by
the separate branch charges and Grassmann antisymmetry.
Use the symmetry $\psi^\pm(x)\mapsto i\psi^\pm(-x)$.
The initial interaction has this symmetry for an even density
potential and the covariance is odd. Thus the two-leg constant
vanishes. For real parameters one can take a real density potential
even separately in frequency and momentum. Complex conjugation
combined with frequency reversal fixes the momentum integrals,
since $\overline{G(k_0,k_1)}=G(-k_0,k_1)$. It forces real $z_0,z_1$
in the indicated convention and real local quartics. These symmetries
are preserved by the projections onto total degrees in momenta.
A purely local quartic with no remaining variables reproduces itself
to first order. A one-vertex contraction gives at most a momentum
independent tadpole, zero here. Consequently $Y(g,v,0),B(g,v,0)$
are $O(|g|^2)$.

The **comparison** maps $\bar Y,\bar B$ use exactly the same operations
except that the second cutoff in (1) is $c_v(2k)$. In particular
the velocity increment in (2) is unchanged. In this comparison $v$
is a real parameter. For complex $z$ close to zero the cutoff is
fixed and the rational denominator is uniformly invertible on the
support. This defines a holomorphic comparison even when the real
cutoff has no complex extension.

## A space of remainder kernels

Here and below a word means an ordered product of field factors at
relative points in $\mathbb R^2$, integrated over a common translation.
Use finite complex coefficient measures per unit translation, with
the first point at zero. Labels include the branch, creation or
annihilation, and a multiindex of at most two differentiations on
each field. Let $k$ be the even field degree, $d$ the **total** number
of differentiations and $D$ the diameter of the points. Put
$m(2)=2,\ m(4)=1,\ m(k)=0$ for $k\ge6$.

Use the following two kinds of generators for $I$, with the indicated
norm cost per absolute coefficient. Fix a large constant $K$ first
and a large field radius $H$ second.

1. An ordinary word with $d\ge m(k)$ costs $H^k(1+D)^3$.
2. When $d<m(k)$ and $D>1$, keep the **whole** difference of the
   word and its local Taylor polynomial of order $m(k)-1-d$ in the
   displacements of the points. It costs $K H^k D^3$.
   The derivatives already present on the fields are retained.
   Every Taylor term is at the anchor point.

Use the sum of the weighted total variations, including the norm
$H^2|z|_1$ for the derivative increments. This is a Banach space
of representations (a direct sum of weighted measure spaces).
No uniqueness of the representation of an antisymmetric kernel is
required. Order the surviving fields by their inherited order and
always use the first as anchor. A term of type 2 can be expanded
for a contraction at bounded cost into ordinary raw words weighted
by $H^k(1+D)^3$, since every subtracted term is at one point with
coefficient at most $C(1+D)$. The label of a difference is retained
when no field is contracted at a lone vertex. All operations give
identities on exterior fields. One can equivalently keep redundant
labels and project the local coefficients onto the canonical
antisymmetric basis after summation.

For a raw output with $d<m(k)$ subtract the same Taylor polynomial,
recording its local coefficients. For $D>1$ use type 2. For $D\le1$
use the integral Taylor remainder along the straight contraction of
all points to the anchor. It gives ordinary words with exactly $m(k)$
derivatives, diameter at most $D$, and summed coefficient bounded by
$C D^{m(k)-d}$ times the input. The fixed orders and $k\le4$ keep
the number of labels bounded. No field ever needs more than two
derivatives. These are precisely Taylor coefficients in the free
momenta after translation integration. Thus the entire localization,
including the extracted two- and four-leg coordinates, is bounded
from the raw norm with weight $H^k(1+D)^3$ into the stated norms,
giving local quartics weight $H^4$ for this estimate. Restrict the
representation to the invariant symmetries above, or project after
each step by their norm-one averages.

## Why the linear irrelevant part contracts

On an untranslated shape the dilation multiplies a degree-$k$,
derivative-$d$ coefficient by $2^{2-k/2-d}$ and halves the diameter.
The factor four comes from the one common spacetime integral. At
$g=y=0$ consider a single remainder insertion with **no contractions**.

* For type 1 the norm ratio is at most $1/2$.
* A type 2 difference stays a difference after dilation by Taylor
  homogeneity. If $D>2$ the norm ratio is
  $2^{2-k/2-d-3}\le1/4$. For $1<D\le2$ turn it into the integral
  remainder above at diameter $D/2$. Its ratio is at most $C/K$,
  uniformly in $H$. Choose $K$ so this is at most $1/2$.
  Its extracted local part is zero, including at $D=2$.

This is the point of retaining large differences. Repeatedly replacing
them by integrals of derivatives at *all* separations could consume
higher and higher position moments. Here a single cubic weight suffices.

## Connected estimates

The symbols (1) have a common compact annulus and uniform bounds on
every fixed number of momentum derivatives. This holds also after
up to two real parameter derivatives on a sufficiently small domain.
In the comparison it holds on a fixed complex $z$ ball, by ellipticity
there on the annulus. The inverse transforms and their spatial and
temporal derivatives through total order four have uniformly bounded
$L^1((1+|x|)^3 dx)$ norm by integration by parts. Their Gram factors
have bounded Hilbert norms by the finite integral of the absolute
symbol, with up to two powers of momentum on each side. The bounds
hold for the enlarged Gram representation after multiplying by a
tree interpolation Gram matrix of unit diagonal.

For precision consider a connected term of $p$ inputs, with degrees
$k_i$. The Gaussian cumulant is the sum over labelled trees of
differentiated Wick determinants with one contraction per tree edge
and the remaining contractions in an interpolated minor. This follows
by the path-minimum spanning-tree identity proved in
[TREES](../c47_matching_20261218/TREES.md) applied after choosing
external legs. It applies here with the Fourier Gram bound.
Signed derivatives of the fields on an internal line are just
derivatives of the covariance. The product of input diameter weights
and tree-line weights dominates the output weight, since a connected
tree bounds the diameter by the sum of input diameters and tree
distances and $1+\sum a_i\le\prod(1+a_i)$. For each fixed set of
shapes integrate the relative translations from the leaves. The
anchor of the resulting word is a free common translation, so there
is no volume factor. Every tree line uses its weighted integral and
the remaining minor uses Gram. These statements also hold for atoms
of the input measure.

After dividing by the input field weights an external field costs
at most $q_0<1$, say $0.8$, by $2^{-1/2}\max(1,|r_i|)$.
An internal field costs at most $C/H$ including the factors on its
line. All constants here can be chosen before $H$. If $m_i$ of
the $k_i$ fields are internal and the tree degree is $d_i$, the
choices of tree ends cost at most $2^{m_i}d_i!$. There is no further
factorial for the remaining contractions. Thus the sum per vertex
apart from $d_i!$ is bounded by

$$
 \sum_{m_i=0}^{k_i}\binom{k_i}{m_i}
          q_0^{k_i-m_i}(2C/H)^{m_i}
     \le(q_0+2C/H)^{k_i}\le1.                              \tag{3}
$$

Choose $H$ so the base is strictly below one. The constants for
expanding type 2 inputs cost at most a fixed constant per vertex.
The final dilation and localization cost a fixed overall factor.
The tree sum divided by $p!$ is bounded by $8^{p-1}$ after the
degree factorials, by the Prüfer calculation in TREES.
Consequently order $p$ costs at most $C_1^p$ times the product of
the input norms, using $H^4|g|_1$ for the quartic inputs. The argument
first works on finite labelled words and extends by absolute integration
and summation on the weighted spaces.

For a contracted **single** input at the origin take only $m_i\ge2$
in (3). This part is $O(H^{-2})$ uniformly in $k_i$, since
$\sum_{k\ge m}\binom{k}{m}q_0^{k-m}=(1-q_0)^{-m-1}$.
After choosing $H$ larger if necessary the linearized map $D_yY$
therefore has norm at most $3/4$ at the origin. The derivative with
respect to $z$ alone is zero there. The estimate includes Wick
contractions within a single vertex. Omitting those contractions would
give an incorrect linearization.

With the strict slack in (3), one or two parameter derivatives cost at
most polynomial factors in the total number of fields and vertices.
For a covariance mark expand a differentiated determinant by the
marked entry and use Gram on the minor. The differentiated line has
the same weighted-integral or pointwise bound. A second derivative
is handled by the same expansion. The strict slack and geometric
sum absorb the polynomials. The output is thus $C^2$ in the indicated
real variables, including the field normalizations. Fixed-cutoff
holomorphy in $(g,y)$ follows by the same absolutely convergent series,
with the denominator on the complex ball described earlier. The
linearized contraction persists on small balls, uniformly on compact
velocity sets. Taking first the radius in $y$ and then $|g|$ small
ensures invariance of the ball by the quadratic forcing estimate.
For the construction one may treat raw labelled kernels as measures
throughout, using pushforward by the indicated coordinate maps.
These maps do not depend on $g,v,z$. Hence parameter differentiations
do not differentiate moving atoms of a measure.

## Relative cutoff bound

Interpolate **only the inner cutoff argument parameter** between
$v$ and $v'$ on the real segment. The outer cutoff and denominator
are identical. By the shell bounds the difference of symbols and of
their required derivatives is $O(|v'-v|)$, supported in the same
annulus. Telescope in the connected expansion as for one marked
line above. At least one interaction is needed for a nonscalar
output. All operations except this covariance substitution are the
same, including the $z'$ dependence of the normalization in (2).
Thus

$$
 \|Y-\bar Y\|+|B-\bar B|
        \le C(|g|+\|y\|)|v'-v|.
$$

This is exactly (2) of [TRANSFER](TRANSFER.md). In particular it
does not declare an arbitrary smooth change of shell to be an
initial-scale endpoint. It compares the shells at the same prescribed
real velocity, with difference proportional to the velocity update.
