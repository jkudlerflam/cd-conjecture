# Exact inverse-square gap for all the periodic-transfer qubit parents

## Statement

**[Proved]** Fix $m\ge3$, $0<k<m/2$, $\gcd(k,m)=1$,
$q=\tan^2(\pi k/m)$ and **any fixed** $r>0$. On the qubit
chain with Hermitian nearest-neighbour interaction
$$
 H_L=\sum_i |\psi\rangle\langle\psi|_{i,i+1},\qquad
 \psi=(qr^2,-r,r,1),
$$
the smallest strictly positive eigenvalue satisfies
$$
      c_{r,m,k}\,L^{-2}\ \le\ \operatorname{gap} H_L\
         \le\ C_{r,m,k}\,L^{-2}
$$
for all sufficiently large $L$. This includes open intervals
and **both** compatible and incompatible periodic lengths.
Equivalently the finite-size gap exponent is two. The proof
below gives no uniform small-$r$ lower prefactor. The
[dressed upper bound](../qubit_wave_20261218/README.md) gives
a uniform small-$r$ refinement on rings.

This settles the exponent left open by the
[bare trial-state bound](../qubit_resonance_hierarchy_20261116/PARENT_THEOREMS.md).
It concerns the exact curves only. It says nothing about the
existence of a compact unitary Virasoro limit after detuning.

## Compare to all pairs in a finite number of classes

Write $T=\left(\begin{smallmatrix}-r&1\\-qr^2&-r\end{smallmatrix}\right)$.
The bond equation on two nonzero spinors is equivalent to the
second projective spinor being $T$ times the first. The map is
invertible, $T^m$ is scalar, and for $0<g<m$ the eigenlines
of $T^g$ are distinct and simple. These facts follow by taking
the ratio of the eigenvalues $-r\pm i r\sqrt q$.

On an interval of $m+1$ sites the end spins are symmetric in
every zero vector. Indeed applying the invertible onsite maps
$T^j$ to a completely symmetric tensor gives the full kernel.
In the inverse coordinates every adjacent bra is a nonzero
multiple of the antisymmetric bra, by the projective relation.
The two end maps are proportional. Thus local finite-dimensional
comparison to the gap on that interval gives, for $P_{ij}$
the swap,
$$
 \sum_i (1-P_{i,i+m}) \ \le\ C H_L.                              \tag{1}
$$
Every bond is covered a bounded number of times. All constants
below can depend on the fixed parent.

For periodic boundaries use $g=\gcd(L,m)$ classes of sites
modulo $g$. For open boundaries use $g=m$. Swaps in (1)
connect each class by a cycle or path. Class sizes $N_s$
are $N+O(1)$ with $N=\lfloor L/g\rfloor$. Define $K$ by adding

* $1-P_{ij}$ over all unordered pairs within each class,
* the ordered bond $|\psi\rangle\langle\psi|_{ij}$ over all
  pairs from class $s$ to $s+1$, $s=1,\ldots,g-1$,
* only for incompatible rings, the same family from class $g$
  to class $1$. At $g=1$ use all ordered distinct pairs inside it.

Then
$$
               K \le C L^3 H_L,\qquad \ker K=\ker H_L.            \tag{2}
$$
For the comparison, implement any within-class transposition by
walking along a simple path and back. To implement an ordered
bond, transport a physical bond of the required class type by
at most two such transpositions. When $g=1$, map the first
endpoint and then the second while fixing the first, using
endpoint transpositions. Each path edge is used a bounded
number of times per ordered pair. In the norm of a product
difference, telescope with unitary factors on the left and
apply Cauchy--Schwarz. Since
$\|(1-P)v\|^2=2\langle v,(1-P)v\rangle$, the cost per pair
is bounded by $C L$ times (1) and the physical energy.
Summing $O(L^2)$ pairs yields (2). For the reverse kernel
inclusion all physical bonds are included on incompatible
rings. For $g=m$, apply $T^s$ on each spin of class $s$ as
above. The class symmetries and the path of class bonds require
complete symmetry in inverse coordinates. This also annihilates
all omitted physical bonds since $T^m$ is scalar.

It suffices to prove a gap of at least $cN$ for $K$.
The class permutation groups commute with $K$. Outside
the subspace symmetric in each class, the swap sum already
costs at least $\min_s N_s$. On a class of $n$ spins this
sum is $(n/2)(n/2+1)-\mathbf S^2$, by the spin-$1/2$
swap formula. It remains to treat the joint symmetric subspace.

## A coercivity estimate on the symmetric subspace

For each kept **class edge** $\alpha=(s,t)$ put
$$
 Q_\alpha(z)=\langle\psi|z_s\otimes z_t\rangle,
 \qquad z_s\in\mathbb C^2.
$$
When $g=1$ this gives $qr^2 z_0^2+z_1^2$ on the single
spinor. The coefficients are real. On the product of unit
three-spheres let $J(z)$ have columns $\nabla Q_\alpha(z)$,
with both coordinates of every spinor included. There is a
$\delta>0$ such that
$$
    |J(z)b|^2+\sum_\alpha |Q_\alpha(z)|^2\,|b|^2
          \ \ge\ \delta |b|^2.                                  \tag{3}
$$
It suffices by compactness to check full column rank at
the joint zeros. In projective coordinates the path equations
solve successively for each next spinor, with nonzero derivative
since $T$ is invertible. Each equation in local affine charts
differs by a nonvanishing factor from this graph equation.
When the closing edge is included, the last equation after
substitution imposes a fixed point of $T^g$. The two eigenvalues
have distinct ratio from one, so the derivative of the fixed
point equation is nonzero on either eigenline. This includes
the self-edge case. Thus the differentials are independent
already on the projective charts. Dropping the redundant
closing edge for compatible rings is essential in this argument.

Identify the symmetric subspace with polynomials of degree
$N_s$ in each spinor, with monomials orthogonal of squared
norm the product of their individual factorials. Write
$a_i=\partial_{z_i}$ and $a_i^*=z_i$ over all coordinates,
$D_\alpha=Q_\alpha(a)$, and $D$ for their column.
On this subspace $K=D^*D$. Contracting specified sites from
distinct classes gives $D_\alpha/\sqrt{N_s N_t}$ on symmetric
states. From the same class the divisor is
$\sqrt{N_s(N_s-1)}$. The sums over ordered pairs cancel
these factors in the energy, including the self-edge case.

For $y=Dx$ one has $D_\alpha y_\beta=D_\beta y_\alpha$.
The following exact rearrangement is useful, writing
$B_{i\alpha}=(\partial_i Q_\alpha)(a)$,
$G_{\alpha\beta}=\frac12\sum_{ij}
(\partial_{ij}Q_\alpha)(\partial_{ij}Q_\beta)$:
$$
 \|D^*y\|^2=
 \sum_{\alpha,\beta}\|D_\alpha y_\beta\|^2+
 \sum_i\left\|\sum_\alpha B_{i\alpha}^*y_\alpha\right\|^2-
 \sum_{\alpha,\beta} G_{\alpha\beta}
                  \langle y_\alpha,y_\beta\rangle.              \tag{4}
$$
Indeed commute $D_\alpha$ past $D_\beta^*$.
The uncontracted term gives the first sum by the equality
of cross derivatives. The commutator is
$\sum_i B_{i\beta}^* B_{i\alpha}+G_{\alpha\beta}$.
Reversing the two linear factors subtracts $2G_{\alpha\beta}$,
giving (4). Inner products across different multidegrees are zero.

For a polynomial $y_\alpha$ of multidegree $n_s=N_s-d_{\alpha s}$
with $d_{\alpha s}$ the number of endpoints in class $s$,
let $Y_\alpha(z)=\sqrt{\prod_s(n_s+1)!}\,y_\alpha(z)$ on
the product of spheres with normalized uniform measure.
This is an isometry into $L^2$. On one sphere the integral
of $|z_0^a z_1^b|^2$ is $a!b!/(a+b+1)!$, by integration
on $|z_0|^2\in[0,1]$ with independent uniform phases.
Multiplication by a coordinate of class $s$ in these
isometries is multiplication by $\sqrt{n_s+2}\,z_i$.
Consequently the second sum of (4) is
$$
 N\int |J(z)Y(z)|^2 + O(1)\|y\|^2,                               \tag{5}
$$
since for each $i$ all terms in the inner sum have the same
output multidegree, and the factors are
$\sqrt N+O(1/\sqrt N)$.

The first sum in (4) is nonnegative. Retain a fraction $1/N$
of it. Commuting each quadratic past its adjoint changes its
squared norm by at most $C N\|y_\beta\|^2$ on the indicated
degrees, by the same linear commutator calculation. Thus
$$
 \frac1N\sum_{\alpha,\beta}\|D_\alpha y_\beta\|^2
       = N\int\sum_\alpha |Q_\alpha(z)|^2 |Y(z)|^2
             +O(1)\|y\|^2,                                     \tag{6}
$$
using the two multiplication factors $N+O(1)$ in
$D_\alpha^*$. Inserting (5),(6) in (4) and applying (3)
gives $\|D^*y\|^2\ge(N\delta-C)\|y\|^2$ on the range
of $D$. This bounds every positive eigenvalue of $D^*D$
below by $cN$ for sufficiently large $N$. There are only
finitely many possible class diagrams at fixed $m$.
Together with (2) this proves the required lower bound.

## Upper bound

Use the onsite unitary pair $\phi=(1,i r\sqrt q)$,
$w=(i r\sqrt q,1)$ normalized by $\sqrt{1+r^2q}$.
On a single $w$ flip above the $\phi$ product, with amplitudes
$f_j$, the energy is
$r^2(1+q)\sum_j |f_{j+1}-\omega f_j|^2$,
$\omega=e^{2\pi i k/m}$.
On rings choose the phase closest to $\omega$ off the
ground grid as in the [dressed wave](../qubit_wave_20261218/README.md).
This gives $O(L^{-2})$ for a normalized trial orthogonal to
the ground space for any fixed $r$. On open intervals
take $f_j=\omega^j e^{2\pi i j/L}/\sqrt L$.
The projection of this vector onto the subspace symmetric
within each residue has norm $O(1/L)$, since along each
residue the unnormalized geometric sum is bounded by
$|\sin(\pi m N_s/L)|/|\sin(\pi m/L)|=O(1)$.
Subtracting its projection on the true kernel thus preserves
norm $1-o(1)$ and leaves the energy unchanged.

## Provenance and reproduction

Codex (GPT-6), 2026-12-18. Analytic proof. The finite-interval
kernel and bare trial are included to specify the input from
the earlier project work. To check the lower bound it suffices
to verify (1) on $m+1$ sites, the path comparison, the
projective Jacobian and the bosonic identity (4). No numerical
extrapolation or independent review is claimed.

Run `python3 identity.py` in this folder (standard library, under a
second) for exact integer tests of (4) on random polynomial inputs.
The five cases include the single spinor, oppositely oriented edges,
a three-cycle and paths with equal or unequal class sizes.
