# Equal coefficients suffice at every size in the seven-state trimer

## Claim

**[Proved for the selected leading band.]** Take the
[physical seven-state trimer](../d7_fixed_coupling_20261207/CHIRAL.md),
a Hermitian one-site translation-invariant nearest-neighbour
chain with the two conserved charges and the schedule there.
There are 16 reversible supports. Fix **any** real $\beta\ne0$,
including $\beta=1$, and set the imaginary exchange $\chi=\beta e$
with data field $e>0$. Then for every $n\ge1$ the following hold.

* Take any sufficiently large finite express energy $D$ and all
  sufficiently small positive ordinary hoppings $w$. At fixed
  $D,w$ there are $2n$ simple Fermi points in cell units for all
  sufficiently small $e>0$ except possibly a finite set. All
  unordered momentum sums including doubles are distinct outside
  a finite set of fields. Rational choices are available.
* At these fixed $D,w$, for almost every such field the **only**
  integer relations modulo $2\pi$ are multiples of the sum of all
  $2n$ angles. In particular no nonzero number-conserving transfer
  vector is resonant at any order. With $d'=2n-1$, every
  $\sigma>d'(d'+1)-1$ admits a field-dependent $c_0>0$ with
  $$
    \operatorname{dist}(a\cdot k,2\pi\mathbb Z)
         \ge c_0\|a\|_\infty^{-\sigma}
  $$
  off the forced lattice. The same arithmetic conclusions apply
  at **all but finitely many** $w$ for fixed sufficiently large
  $D$ on any simple full-crossing field interval.
* The scalar selection inequalities can hold simultaneously.
  The free chiral counts are $c_L=c_R=n$. The equal strengths
  tie two physical coefficients, with no reduction in the
  number of operator supports. This gives no size-independent
  lower bound on the field or speed, no uniform upper bound on
  coefficient spread and no fixed-coupling interacting CFT theorem.

The argument extends the [all-order result with variable controls](../d8_all_orders_20261219/README.md).
At equal strengths a two-site principal minor of the field and
exchange matrix vanishes. Here the field is tested at the scale
of the weakest orbital. No inverse of that matrix enters.

## The limiting pencil and cyclicity

Index orbitals from $0$ through $N=n-1$, put $m=n+1$,
$s=w^2$, $\delta=D^{-1}$, $E_{jj}=s^j$. Use the
[finite-arm calculation](../d7_fixed_coupling_20261207/CHIRAL.md#the-finite-express-arm-supplies-the-missing-asymmetry)
to write $-D^{2m}T=E C(s,D) E$, $M=C(0,D)$. Set
$$
    G_{ij}=\int_0^\infty f_i f_j,\qquad B_{ij}=\int_0^\infty f_i f'_j,
    \qquad f_i(t)=\frac{t^{2i+1}e^{-4t}}{(2i+1)!}.
$$
The inputs needed are real rational dependence, regularity at
$s=0$ for fixed large $D$, $M\to G>0$, and
$M-M^T=4m\delta B+o(\delta)$. The last sign follows by
integrating the delay term $-2m\int f_i'f_j$ by parts.
$B$ is skew symmetric.

Use $D^{2m}e=s^{2N}U$. Divide the scaled symbol on both sides
by $E$ to obtain
$$
 H_s(z,U)=z C(s,D)+z^{-1} C(s,D)^T
           +U[P_N-i\beta s J_*+O(s^2)] .                       \tag{1}
$$
Here $P_j$ projects on orbital $j$, and $J_*$ has entries
$1,-1$ at $(N-1,N),(N,N-1)$ respectively, zero elsewhere.
For $n=1$ omit the skew term. This follows directly from
$s^{2N-i-j}$ on the field and current entries.

At $s=0$ the determinant is
$$
    D_n(x)+U D_{n-1}(x),\qquad x=z+z^{-1},
$$
where $D_r$ is the determinant of the first $r$ rows and
columns of $zM+z^{-1}M^T$. These are polynomials by transpose
symmetry, of degree $r$ since the leading minors of $M$ are
nonzero. With $x=\delta y$ and $z$ near $i$,
$\delta^{-r}D_r(\delta y)$ tends coefficientwise to the
corresponding minor of
$$
                            yG+i4mB.                            \tag{2}
$$
Indeed the matrices divided by $\delta$ converge at each
fixed $y$, which suffices by interpolation.

All roots of each limiting minor are real, simple and disjoint
from the roots of the preceding minor. To see this consider
a kernel vector $p$ in dimension $r$ and write $f=\sum p_j f_j$.
Reality and diagonalizability follow from the positive metric
$G$. If the last coefficient vanished, $t^2 f$ would belong
to the test space, whereas
$$
  \operatorname{Im}\int_0^\infty t^2\bar f(y f+i4m f')
                          = -4m\int_0^\infty t|f|^2<0 .         \tag{3}
$$
This also gives simplicity since a repeated eigenspace would
contain such a vector. At a simple zero the adjugate is a
nonzero multiple of $pp^*$, hence its last diagonal entry is
nonzero. This proves disjointness. The same properties of
simplicity and disjointness persist for $D_n,D_{n-1}$ at all
sufficiently large finite $D$, with roots strictly inside
$(-2,2)$.

## Two independent sets of field derivatives

Fix such a finite $D$. At $s=0$ the rational map
$U=-D_n(x)/D_{n-1}(x)$ has degree $n$. In particular its
generic $n$ inverse branches $x_j$ are transitive over
$\mathbb C(U)$. Equivalently the linear polynomial in $U$
is irreducible by coprimality, also as a polynomial in $x$
over $\mathbb C(U)$. Take all roots in one splitting field
including $z_j,z_j^{-1}$ over $x_j$. Take one member of each
pair as $z_j$, and lift both members as $z_{j,+}(s),z_{j,-}(s)$
by simple-root continuation at generic $U$. Define
$$
      Q_j=\left.\partial_s\log(z_{j,+}z_{j,-})\right|_{s=0}.
$$
Only logarithmic derivatives are used, so all these quantities
are algebraic. $Q_j$ is independent of the chosen member and
permuted with $x_j$. Moreover $\sum_j Q_j=0$ since the outer
coefficients of $z^n\det H_s$ are both $\det C(s,D)$.
At $U=0$ all $Q_j=0$ by reciprocity and simplicity.

We first show there is a real value of $U$ at which $Q_j/i$
has one sign on $n-1$ branches and the opposite sign on the
last, for $n\ge2$. To obtain this test choose a sufficiently
large **fixed** $v>0$ and set $U=\delta v$, taking $D$
sufficiently large after choosing $v$. At $z$ near $i$ the
limiting pencil becomes
$$
                 yG+i4mB+vP_N.                                \tag{4}
$$
Its roots are simple and real by the same last-coordinate
argument. As $v\to\infty$, $n-1$ stay bounded and converge
to the roots of the preceding minor by division of the
determinant by $v$. The last diverges by the trace. For each
bounded branch take a $G$-normalized kernel vector $p(v)$
with phase chosen for convergence to $p$ in the smaller
space, padded by a zero. The last equation shows $v p_N(v)$
has a finite limit. Test the limiting equation
$$
       (yG+i4mB)p=-e_N^{\rm basis}\lim_{v\to\infty} v p_N(v)
$$
against the coefficients of $t^2 f$ for $f=\sum_{j<N} p_j f_j$.
Its last test coefficient is $(2N+1)(2N)p_{N-1}$. Thus (3)
gives
$$
 \lim_{v\to\infty}v\,\operatorname{Im}
      (\overline{p_{N-1}(v)}p_N(v))
      =\frac{4m}{(2N+1)(2N)}\int_0^\infty t|f|^2>0.            \tag{5}
$$
Consequently the expectation of $-iJ_*$ is positive on all
$n-1$ bounded branches for large fixed $v$. This argument
uses the test at the **limit vector** only.

At finite large $D$, all $x_j$ at this test field are real
and near zero by (4). For the member near $i$, write
$z=\exp(ik)$ and take a kernel vector $p_D$ converging to
$p(v)$. The denominator
$p_D^*(\partial_k H_0)p_D$ tends to $-2p(v)^*G p(v)=-2$.
For its reciprocal the kernel vector is conjugated and the
denominator changes sign. The term from $\partial_s C$ in
the numerator of the implicit derivative has equal expectation
on the two members. The current has opposite expectations.
Hence
$$
      Q_j/i=-2\beta U\,
       \frac{p_D^*(-iJ_*)p_D}{p_D^*(\partial_k H_0)p_D}.
$$
Equation (5) gives the common strict sign for the $n-1$
branches. The remaining sign follows from the zero sum.

Now consider an identity of differentials in $U$ over the
constant field
$$
        \sum_{j=1}^n a_j\,d\log z_j + \sum_{j=1}^n b_j\,dQ_j=0 . \tag{6}
$$
At $U=\infty$ there is one diverging $x_j$ of order $U$ and
all others tend to finite roots of $D_{n-1}$. Exactly one
chosen $z_j$ has a zero or pole there. In any local series
parameter the residue of its logarithmic differential is
nonzero and every exact differential $dQ_j$ has zero residue.
Transitivity carries each index to this exceptional one,
forcing all $a_j=0$. The remaining sum $\sum b_j Q_j$ is
constant and vanishes at $U=0$. By applying the automorphisms
and evaluating at the sign test, all $b_j$ must be equal.
Indeed for real parts choose a maximal coefficient to be on
the exceptional branch and subtract that maximum from every
coefficient. Any strict inequality would make the weighted
sum nonzero. Repeat for imaginary parts. For $n=1$ the
residue alone suffices.

## Return to fixed nonzero hopping

Take as $2n-1$ analytic functions of $U$ the logarithmic
derivatives with respect to $U$ of one lift per pair and
the logarithmic derivatives of $n-1$ pair products divided
by $s$. These extend to $s=0$. Their limits are independent
over the constants by (6), so their Wronskian in $U$ is
nonzero at some regular point. This criterion follows, for
example, by constant elimination to analytic germs of distinct
vanishing orders, whose leading Wronskian has a Vandermonde
factor. By continuity the Wronskian remains nonzero there for
all sufficiently small $s>0$. Thus the $2n$ individual phase
derivatives span dimension $2n-1$. Their unique relation is
the sum. This works with the other controls **fixed**.

For clarity the exceptional set in $s$ can be taken finite.
Form the Wronskian of any $2n-1$ individual logarithmic
derivatives at a generic $(s,U)$. Its square is symmetric in
the roots because changing the omission or ordering only
changes a sign. Implicit differentiation therefore makes this
square rational in $(s,U)$. It is nonzero by the previous
paragraph, so outside finitely many $s$ it is nonzero as a
rational function of $U$. Exclude also poles of the transfer,
zero leading coefficient and identically vanishing discriminant
by the same argument. This proves independence on every
simple-root field interval for the remaining hoppings.

For fixed sufficiently large $D$ and sufficiently small
$w>0$, $C+C^T>0$. At small positive fields the physical
symbols at zero and $\pi$ have opposite definite signs. Thus
there are $n$ crossings per half circle whenever the roots
are simple, by spectral flow and degree. The discriminant
of all unordered products including squares cannot vanish
identically by the derivative independence. It is rational
in the field, giving at most finitely many exceptions.
For general integer relations use analyticity and a countable
union, then the [one-variable sublevel proof](../d7_all_even_20261218/PROOF.md#polynomial-lower-bounds-for-almost-all-controls)
after dropping one phase and subtracting its integer coefficient
from every coefficient. This at most doubles the norm.

Finally in the [selector estimates](../d7_fixed_coupling_20261207/CHIRAL.md#scalar-selection-at-the-finite-certificate-controls)
$\bar B_n=O_n(D^{-2n-1})$ uniformly for $w\le1/2$,
$\bar b_{n-1}\asymp_n D^{-2n}$, and $F_n$ is bounded below
by the zero-hop return of order $1/D$. Hence $\kappa=5\bar B_n$
and the stated $\nu,\rho$ there meet all strict inequalities
for sufficiently large $D$. The weak field and exchange do
not change that order. This also explains why one can choose
a finite integer $D$ before making the small-hopping choice.

Proof and internal checks by Codex (GPT-6), 2026-12-19.
No independent review. No numerical hypothesis or computation
is needed to reproduce the argument.
