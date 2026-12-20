# Gaussian count fluctuations at the square-root logarithmic scale

**[Proved.]** Use the [unrestricted physical qubit hypotheses](FLUCT_SPIN.md)
with the actual shifted chemical potential, $|k|\le C\lambda$,
$\epsilon^2/e\le C$ and the thermodynamic limit first.
Take translation-invariant equilibrium, including ground states.
The statement also holds for [the symmetric gas](FLUCT_PRESSURE.md)
at pressure deficit $o(\lambda^3/(BZ))$ with translation
invariance up to a number phase. Let
$$
 Z=\sqrt{\log(1/\lambda)},\qquad \delta=\lambda/Z .
$$
We measure particle counts on actual intervals of order
$Z/\lambda$ sites. No temperature or tilt condition for
removing a number average is needed for these observables.

Use the [detuned branches](DETUNED_BOX.md) in the strictly
occupied and strict vacuum regimes and near attractive
coexistence. The zero-density edge $w=0,\beta\ge c>0$
is also allowed. On the positive branch put
$$
 p=\frac{-2b\beta+\sqrt{4b^2\beta^2+3C_3 w}}{3C_3},\quad
 A=p(6 C_3 p+4 b\beta),\quad
 E(q)=\sqrt{h q^2(h q^2+2A)}.
$$
In coexistence use any fixed bounded interval of positive
length in scaled coordinates to label the sample occupied
if $N_I>Z |I|(-b\beta/(2C_3))$, where $|I|$ is its
scaled length. Otherwise label it vacuum.
Use the unique branch when only one is present. Let $p_*$ be
$p$ on occupied samples and zero otherwise. Write $a=1$
in the strictly occupied regime, $a=0$ in vacuum or at
the stated edge and $a=\min(1,\rho/(\lambda p))$ near
coexistence with $\rho$ the actual density.

For any real compactly supported step function $f$ with
finitely many jumps, let $n_j$ count occupancy at site $j$
and set
$$
      Y_\lambda(f)=\frac{\sum_j f(j\delta)n_j-Z p_*\int f}{\sqrt Z},
      \qquad \widehat f(q)=\int_{\mathbb R} f(y)e^{iqy}\,dy .
$$
With $D$ the occupied event,
$$
 \begin{aligned}
 \mathbb E[1_D e^{iY_\lambda(f)}]
    &=a\exp\left(-\tfrac12\mathcal V(f)\right)+o(1),\\
 \mathcal V(f)&=p\int_0^\infty |\widehat f(q)|^2
       \frac{h q^2}{E(q)}\coth\frac{E(q)}{2t}\,\frac{dq}{\pi},\\
 \mathbb E[1_{D^c}e^{iY_\lambda(f)}]&=1-a+o(1).
 \end{aligned}                                                    \tag{FF1}
$$
Use one in place of the hyperbolic cotangent at $t=0$,
the continuous extension at $q=0$, and omit the variance
when there is no occupied branch. This is joint convergence
in law for any finite family, with the actual parameters
on the right. It makes no claim of convergence of unbounded
moments. Any finite collection of labelling intervals agrees
with probability tending to one. The physical occupied weight
is selected as in [the corrected crossover](FLUCT_SPIN.md#which-side-wins).
At zero temperature the occupied Gaussian variance of each
nonzero test is strictly smaller than $p\int f^2$ since
$A>0$. Thus extending [the shorter Poisson law](ROOT_COUNT.md)
to these intervals would give the wrong limiting fluctuations.

## Block to quadrature

First take the gas. Work along a subsequence with limiting
parameters, density ratio and characteristic functions.
The variance expression is continuous by domination, using
$0\le s_t(q)\le1+2t/(h q^2+2A)$ for the multiplier in
(FF1). Choose arbitrarily large $R_0$, and a dyadic block
of $S$ units of $J=\lfloor1/\lambda\rfloor$ sites with
$R_0\le S/Z<2R_0$. Take further subsequences as in
[the gap estimate](FLUCT_GAP.md), with $S/Z\to R$.
In the rest of the proof $p_i^*,t^*,A_i^*$ denote parameter
limits, distinct from the actual sample centring $p_*$.
The limiting branch weights agree for every such block by
(FC1), because the positive branch has density bounded
away from zero.

Place translated copies of the sample inside the middle
half of the block, using integer site translations that
converge in scaled coordinates to prescribed translations
$y$. Write $f_y$ for the translated test on $(0,R)$.
For one copy let $f_j$ be its discrete values and $\bar f$
their mean over the full block. First consider the contrast
$$
            \frac1{\sqrt Z}\sum_{j=1}^{SJ}(f_j-\bar f)n_j.
$$
On branch $i$ its characteristic function tends, with
that branch's weight, to
$$
       \operatorname{Tr}\gamma_i
           \exp\big(i\sqrt{p_i^*}X(P_\perp f_y)\big).             \tag{FF2}
$$
Here $P_\perp$ removes the average on $(0,R)$. The excitation
coordinates use the unitary dilation in (FG3).

Indeed in the $(0,1)$ representation use the lattice step
vectors $v_\lambda=\sqrt{S/Z}(f_j-\bar f)$. They converge
in $L^2$ to the dilated projected test and are uniformly
bounded at fixed $R$. Use [the excitation isometry](FLUCT_MODES.md)
at fixed total count $n$. On the range up to $k$ excitations
the contrast acts by the two creation and annihilation
terms of [the cell proof](FLUCT_CELLS.md#the-positive-branch)
with coefficients $\sqrt{(n-j)/S}$ and
$\sqrt{(n-j+1)/S}$ at excitation number $j$, plus a
number-preserving term of norm at most $k\|v_\lambda\|_\infty/\sqrt S$.
Thus all fixed powers on this range converge in norm on the
embedded domain when $n/S\to p_i^*>0$. For $p_i^*=0$ all
positive powers tend to zero on the available domain even
if $n<k$. On $n/S\le C$, the $l$th power has bound
$C_R^l\sqrt{(k+l)!/k!}$, since $j/\sqrt S\le\sqrt{Cj}$
for $j\le n$. The exponential series therefore passes
uniformly on each such range. Use concentration of $n/S$
and trace compactness to discard the other counts and
then the large excitation tail. This proves (FF2).

The same argument for any fixed labelling interval gives
tight contrasts. Dividing its uncentred count by $Z$
therefore gives its scaled length times the block branch
density up to $o(1)$ in probability. This proves agreement
of the labels, also for any finite number of copies at
fixed $R$. No conditioning on a rare label is needed.

## Constant mode and spatial averaging

For a fixed copy, replacing the block assignment by the
local one in a bounded characteristic test costs $o(1)$
at fixed $R$. The difference from the contrast, with the
block label, is
$$
             \bar f(n-S p_i)/\sqrt Z+o(1).
$$
The deterministic error follows from the Riemann sum
for the finitely many steps and $\lambda J=1+O(\lambda)$.
The prefactor $|\bar f|\sqrt{S/Z}\le C_f/\sqrt R$ in
the limit. For a fixed positive tolerance the limsup
probability of exceeding it is $O_f(\log(2+R)/R)$ with
a tolerance-dependent constant, by (FG1) clipped at
a sufficiently small positive multiple of $R$. On a
massive vacuum branch use tightness of $n$ instead.
This bound is uniform over the translated copies.
Hence the difference in characteristic functions vanishes
as $R_0\to\infty$. In particular it is not necessary to
assume the constant mode itself is Gaussian.

By translation invariance of the count tests we may average
over at least $c_f R$ copies with disjoint supports in the
middle half, including the labelling interval in each
support bound. At fixed $R$ these are finitely many
translations. In (FF2) a zero branch now gives just its
weight. For a positive branch of nonzero limiting weight
apply [the quadrature comparison (FG3)](FLUCT_GAP.md#many-disjoint-quadrature-tests)
to $\sqrt{p_i^*} f_y$. Its Gaussian exponent involves
$$
  \frac{p_i^*}{R}\sum_{j\ge1}s_{t^*}(q_j)
     \left[|\widehat f(q_j)|^2+
          \operatorname{Re}(e^{2i q_j y}\widehat f(q_j)^2)\right],
                \qquad q_j=\pi j/R.                              \tag{FF3}
$$
This is the variance, by squaring the real cosine coefficient.
The first term tends to the integral in (FF1). The second
vanishes uniformly on the chosen interior translations.
Indeed $|\widehat f(q)|\le C_f/(1+|q|)$ gives a uniform
tail bound, and on a fixed compact interval the geometric
sums of $e^{2\pi i j y/R}$ are bounded independently of $R$
for $y/R$ bounded away from 0 and 1. Approximate the
continuous multiplier there by steps. These estimates
and the constant-mode bound prove (FF1) by taking
$R_0\to\infty$ after the original subsequential limits.

## Transfer to physical counts

Use the [physical precision comparison](FLUCT_SPIN.md#precision-of-the-reduction)
on the equilibrium state. It gives the symmetric gas deficit
$o(\lambda^3/(BZ))$ including the actual shifts. Number
averaging cannot hurt that test and preserves all joint
count laws. The [density comparison](MIX_THIN.md#from-the-physical-chain-to-a-thinned-count)
changes $\rho/\lambda$ by $o(1)$. The local rotation and
erasure bounds at the end of [the thinning estimate](THIN.md)
apply to a containing interval of $O(Z/\lambda)$ sites.
For clarity, writing $l$ for that number of sites, the
earlier rotations cost
$$
 O\!\left(|\epsilon|\sqrt{l(1+Z)}
        + l\epsilon^2+\sqrt{(l+1)f_{\rm fail}}+|\epsilon|\right)
                   =o(1)
$$
by $\epsilon^2=O(\lambda^{3/2}/Z)$ and the failure bound
in that estimate. The quartet rotation costs a positive
power of $\lambda$ times $O(1+Z)$. The remaining local
number gauge leaves the joint counts unchanged. Thus
their distribution on the whole sample changes by $o(1)$
in total variation. The centred exponential tests are
bounded even when the two branch centres are far apart.
This finishes the physical statement.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
