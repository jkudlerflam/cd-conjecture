# The residual thermal particles on the vacuum branch

**[Proved.]** Use [the joint count hypotheses](FLUCT_FIELD.md)
in strict vacuum or near attractive coexistence. We resolve
the **unscaled** counts in the vacuum component. Here
$m=-w$ is bounded below by a positive constant.
Write $Z=\sqrt{\log(1/\lambda)}$. For any compact interval
of scaled length $l>0$, use the lattice spacing $\lambda/Z$,
and label vacuum by $D^c$ as in (FF1). In strict vacuum
set $D^c$ to the whole event. Put
$$
 c(q)=\frac{1}{e^{(m+h q^2)/t}-1},\qquad
 C_l(u,v)=\int_{\mathbb R}e^{iq(u-v)}c(q)\,\frac{dq}{2\pi}
                         \quad(0<u,v<l).
$$
At $t=0$ put $c=0$. The joint subprobability of any finite
collection of subinterval counts and $D^c$ converges in
total mass norm to $1-a$ times the following law, using
the actual parameters at each step.

Draw a centred circular complex Gaussian function in
$L^2(0,l)$ with covariance $C_l$. Given this function $z$,
use a Poisson process of intensity $|z(u)|^2du$. In particular
if $B_l$ denotes the total count in this law, then
$$
 \mathbb E s^{B_l}=\det(I+(1-s)C_l)^{-1},\qquad 0\le s\le1.       \tag{FV1}
$$
Equivalently, sum independent geometric counts with means
the eigenvalues of $C_l$. Their sum has finite mean
$l\int c(q)dq/(2\pi)$, bounded on the stated parameter sets
at fixed $l$. This gives a nonempty component at positive
$t$ whenever the vacuum weight persists. At zero temperature
it gives the empty interval. This result concerns the
massive branch and excludes the zero-mass edge.

## Keep the constant oscillator

In the symmetric gas take fixed large blocks $S J$ with
$S/Z\to R$ as in [the gap estimate](FLUCT_GAP.md).
Use a subsequence with convergent parameters, density ratio
and positive limiting vacuum weight $a_0$. Zero weight
needs no conditional argument. Use stars for parameter
limits. The conditional number-averaged vacuum branch
on a whole block has a trace limit $\chi$ after subselection,
now on the full Fock space over $(0,1)$ including the
constant mode. Indeed the total count is tight by the
massive branch estimate. The tail bounds on modes orthogonal
to the constant in [the compactness proof](FLUCT_MODES.md#compactness-and-entropy)
still apply, giving high mass in one finite-dimensional
space. The limit commutes with total number. At fixed number
the old isometry simply deletes the constant occupation.
In particular the old $\sigma_0$ is obtained by applying
these isometries and summing the diagonal blocks of $\chi$.

The vacuum term in (FC2) can now retain
$m^*\operatorname{Tr}\chi N$ for the **whole** count in
place of $m^*\operatorname{Tr}\sigma_0\mathcal N$,
before multiplication by $a_0$. This is the same clipped
test of $n$ in [the vacuum step](FLUCT_CELLS.md#the-vacuum-branch),
passing directly to the trace limit before removing the
clip. The Neumann energy is unchanged by restoring the
constant. Consequently the weighted sum of oscillator
gaps in the [pressure budget](FLUCT_GAP.md#retaining-the-block-count)
also pays $a_0 m^*\operatorname{Tr}\chi N_0$,
where $N_0$ is the constant occupation. In particular
this expectation is $O_{a_0}(\log(2+R))$.

Let $H_0$ be the second quantization of
$m^*-hR^{-2}\partial^2$ with Neumann ends. With $\Phi_0$
its log partition function times $t^*$, zero at $t^*=0$,
$$
  \Phi_0(t^*)-t^*\mathcal S(\chi)+\operatorname{Tr}\chi H_0
                        \le C_{a_0}\log(2+R).                    \tag{FV2}
$$
To verify the entropy change, dephasing $\sigma_0$ in
excitation number gives exactly the partial trace of $\chi$
over the constant mode. Thus
$\mathcal S(\sigma_0)\le\mathcal S(\chi_\perp)
 \le\mathcal S(\chi)+\mathcal S(\chi_{\rm const})$.
The last entropy is $O_{a_0}(\log(2+R))$ by the geometric
bound at its mean. Restoring the extra term in the log
partition function costs only a bounded amount because
$m^*>0$. These comparisons have finite entropies by the
mode energy bounds and the constant count estimate.

## Spatial tests in a massive Gibbs state

For $t^*=0$ the expected number in $\chi$ is at most
$C_{a_0}\log(2+R)$ by (FV2). Its average over $k\ge cR$
disjoint samples of a fixed length therefore tends to
zero. Now suppose $t^*>0$. Equation (FV2) bounds the
relative entropy of $\chi$ to the full oscillator Gibbs
state by $C_{a_0,t^*}\log(2+R)$. Work in dilated coordinates
$(0,R)$. The reference is a mixture of normalized coherent
states with a centred circular complex Gaussian amplitude
of covariance $c^*(\sqrt{-\partial^2})$, using Neumann
conditions. Indeed in each mode phase averaging gives
Poisson counts at the squared amplitude and integrating
against an exponential of mean $c^*(q_j)$ gives the Gibbs
geometric law. Summability of the means at finite $R$
justifies the product by truncation. Given the amplitude,
the process of counts is Poisson with the stated intensity,
by orthogonal decomposition into disjoint spatial supports.

For a real count test bounded by one, average its outcomes on
$k\ge cR$ disjoint copies in the central half of the block.
The centred log moment of the average under the reference
is at most $C r^2/k$ at every real argument $r$. Indeed
given the field the outcomes are independent and the bound
holds around their conditional mean by the bounded-variable
inequality (the second log derivative is a tilted variance
at most one per copy). The conditional mean is Lipschitz
in the field with constant at most $2/\sqrt k$, by
disjointness and the pure-state trace distance
$$
              2\sqrt{1-e^{-\|z-z'\|^2}}\le 2\|z-z'\|
$$
on each copy. The covariance has bounded operator norm
uniformly in $R$. Apply the Gaussian interpolation of
[(FG3)](FLUCT_GAP.md#many-disjoint-quadrature-tests)
on finitely many modes, then pass to the limit in mean
square at each $R$. The same measured entropy inequality
as there bounds the difference of expectations of the
average by $O_{a_0,t^*}(\sqrt{\log(2+R)/R})$.

On each interior copy the reference covariance restricted
to the sample tends in trace norm to $C_l^*$ as $R$
increases. To see this, separate the cosine products
into the difference and reflected-sum kernels as in
[(FF3)](FLUCT_FIELD.md#constant-mode-and-spatial-averaging).
The weight $c^*$ is smooth with rapidly decreasing tail.
The constant mode costs $O(1/R)$ on the sample, the
difference kernel converges by Riemann sums and the
reflected part tends uniformly to zero by geometric
summation. Thus matrix elements and traces converge
uniformly. For positive operators these imply trace-norm
convergence by projecting to a finite-rank subspace
carrying all but a small trace, then bounding the cross
block by Cauchy-Schwarz. Equivalently the Gaussian fields
on the sample converge in distribution in $L^2$, since
the same finite-rank projections give small expected
squared tails. Conditional count tests have bounded
continuous expectations there by the coherent-state
bound. This proves convergence of the reference tests
to their asserted law.

## Return to qubits

For fixed $R$ the original counts on any finite family
of scaled intervals in the block converge in the vacuum
submixture to those of $a_0\chi$. This follows from its
trace convergence and strong convergence of the lattice
interval multipliers, first on finite-particle vectors.
Integer translations approximate any desired finite
placements. By [the branch agreement](FLUCT_FIELD.md#block-to-quadrature)
one may replace the block label by a translated local
one on each copy at a vanishing cost. Thus translation
invariance identifies the original single-sample
expectation with the averaged test after the first limit.
Take $R$ large and apply the preceding bounds. The limit
is independent of the selected subsequence, with the
actual weight and covariance varying continuously as
in (FF1). The count space is discrete and the masses
converge, so convergence at each atom implies convergence
in total mass norm. The [physical transfer](FLUCT_FIELD.md#transfer-to-physical-counts)
applies unchanged to these events. Diagonalizing $C_l$
and integrating the conditional Poisson generating function
gives (FV1).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
