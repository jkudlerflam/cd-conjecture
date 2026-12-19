# Physical interval entropy for the two range-three families

## Result and scales

**[Proved, simultaneous limits]** Use the hypotheses and definitions
of the [thermal comparison](THERMAL.md), including even $n$ and
the definite symmetric part of the limiting transfer. Use
$L=bJ$, $\Delta=t^4g^4$, $\xi=t(1+|\log t|)^p$. For any one-site
translation-invariant density matrix $\rho$ of excess at most
$J\Delta\varepsilon$ above the physical ring minimum, define
$$
 \zeta=\varepsilon+\xi/g^4+
 \begin{cases}
 0,&\text{fixed sufficiently small }g>0,\\
 g^2,&g\to0 .
 \end{cases}
$$
Take $t\downarrow0$, $\ell,J\to\infty$, on rings exceeding the
polynomial-in-$1+|\log t|$ size threshold of the comparison.
If $\ell(\sqrt\zeta+J^{-1})\to0$, then on $b\ell$ consecutive
physical sites, in natural units,
$$
                       S_\rho(b\ell)=(n/6+o(1))\log\ell .         \tag{1}
$$
In particular take $\varepsilon=0$ for ground states. For
unrestricted Gibbs states replace $\sqrt\varepsilon$ in the
scale condition by $T/\Delta$. These statements allow
thermodynamic limits along compatible rings first. At the
moving $g=t^{1/5}$ in the two constructions the required
ground-state small parameter is
$t^{1/10}(1+|\log t|)^{p/2}$, in addition to $1/J$.
The logarithmic coefficient is unbounded already on four physical
states with three-site interactions. No coefficient at fixed
couplings and arbitrarily long intervals is asserted.

## The physical sample and its spin state

Use the exact circuits and the block measurement of
[COMPARISON.md](COMPARISON.md). Before measuring, average the
rotated state over all cyclic translations. Individual circuits
may depend on colours. The lower comparison and the uncovered
count on its right-hand side are translation invariant, so their
expectation estimates are unchanged. The averaged state's marginal
on any interval of length $b\ell$ is within
$C\ell t^2(1+|\log t|)^p$ in trace norm of the original, by
the local circuit bound and translation invariance of $\rho$.
Enlarge $p$ to include the cone estimates if necessary.

In each measured block discard the uncovered sites, join the good
runs in order and insert $m_{\rm bad}/b$ product-state payloads
at a cut between runs, choosing even product states. Average over
whole-cell translations and spin parity. Call the resulting
spin density matrix $\sigma$. Let $X$ be $X_g$ at fixed mixing or
$X_0$ in the moving case. Then
$$
 \mathbb E\,m_{\rm bad}/J\le Cg^4\zeta,\qquad
       \operatorname{Tr}\sigma X-\min X\le CJ\zeta.               \tag{2}
$$
Indeed joining and filling costs $C\Delta m_{\rm bad}$, absorbed
by half the spacing margin in (1) of the comparison. Subtract
the perfect-origin upper trial including its $C\omega\xi L$
error. Translation and parity averaging preserve the spin energy.
In the moving case $\|X_g-X_0\|\le C J g^2$. This gives the two
claims since the remaining energy excesses are nonnegative.

The circuit trace bound times the interval length tends to zero.
To bound the entropy cost of the record measurement, copy its
classical local labels into registers by controlled operations on
a fixed neighbourhood. These can be arranged in boundedly many
layers. The only gates that can change the entropy across the
two interval boundaries act on a bounded number of sites and
registers there. Their cost is $O_n(1)$ by the entropy triangle
inequality. The internal registers after copying are classical
on tracing out the original configuration, with Shannon entropy
bounded by
$$
                 \log b+h_2(p_{\rm bad})+C\ell p_{\rm bad},
 \qquad p_{\rm bad}\le C\ell g^4\zeta .
$$
Indeed, unless the slightly enlarged interval meets an uncovered
site, the records are fixed by one of $b$ origins. On the exception
the record alphabet per site is fixed. Discarding the internal
registers costs at most this entropy. This treatment includes
the records of guards whose recognition uses adjacent sites.
Discarding exterior registers does not affect the marginal.
We have $\ell p_{\rm bad}=o(1)$. Mixing over physical data parity
costs at most $\log 2$. In an unbroken piece of the observed
sample its action is exactly parity on the retained bits, as
the other letters are fixed or traced out.

As in the [six-state sampling comparison](../d6_entropy_20261218/README.md),
condition the resulting mixture on avoiding the uncovered sites
and on the local origin. This costs only $O_n(1)$ in entropy
plus a vanishing contribution from the exceptional fraction.
Trim to $\ell-1$ complete cells. At each origin and in each
global block, all but at most $C_b\ell m_{\rm bad}$ of the $J$
possible spin starts then correspond to unchanged physical
samples in the same order. Exclude the inserted cells and the
$\ell+O(1)$ starts before each cut. With no uncovered sites
all starts work. The sampling weights per such start are $1/L$
physically and $1/J$ in the spin state. Thus for each origin
the probability is $1/b+O(\ell g^4\zeta)$ and the conditional
spin marginal differs in trace norm from that of $\sigma$ by
$O(\ell g^4\zeta)$. No independence of the good runs is needed.
Entropy continuity and the bounded endpoints now give
$$
                     S_\rho(b\ell)=S_\sigma(\ell-1)+O_n(1)+o(1).  \tag{3}
$$

## Coincident crossings and entropy

Use the [Majorana doubling and twist convention](../d7_scaling_20261218/README.md)
within each parity sector. Two equal even copies give a complex
excitation matrix $h(k)$ as in [THERMAL.md](THERMAL.md). Their
interval entropies add, and mixing the two parity sectors of the
spin state costs at most $\log2$. The fixed reference is taken
at $g$ or 0 according to (2). Its negative band sum is continuous,
piecewise analytic, with bounded derivative jumps. The two grids
of twists therefore have sea energies within $O(1/J)$ of each
other, by the $O(1/r^2)$ Fourier coefficient bound. The parity
correction costs at most $C/J$ by using a mode nearest a crossing.
The number of excitation energies within $u$ of zero is at most
$C(1+Ju)$ by the nonzero slopes with finite multiplicity.
Counting modes below $\sqrt\zeta+1/J$ and using (2) for the
rest bounds the parity-weighted excitation density in the doubled
state by $C(\sqrt\zeta+1/J)$.

We detail why the free covariance calculation applies when several
crossings have the same momentum. At a zero of multiplicity $m$
the compressed derivative is definite by the pencil argument in
[THERMAL.md](THERMAL.md). The whole soft spectral subspace is
isolated from the other bands in a neighbourhood of the zero.
Its analytic projector is therefore added to, or removed from,
the negative-energy projector $P(k)$ as a single rank-$m$ jump.
The side limits are nested. The counting symbol
$I+(e^{i\theta}-1)P(k)$ for $|\theta|<\pi$ has jump ratio
with $m$ eigenvalues $e^{\pm i\theta}$ and the others one.
It and its inverse are strictly accretive after opposite scalar
rotations. Thus the argument of
[the free entropy proof](../d8_microscopic_matching_20261207/FREE_ENTROPY.md)
applies with $m$ times the rank-one squared-log trace in
[Basor, Ehrhardt and Virtanen, Corollary 2.4, Eq. (2.14)](https://arxiv.org/pdf/2307.00825).
The jump ranks sum to $2n$. The trace-norm bound on the
cross-boundary covariance uses finitely many fixed jump matrices
and is unchanged. The doubled infinite-sea entropy is consequently
$(n/3+o(1))\log\ell$.

Finally apply steps 2 and 3 of the
[restricted covariance argument](../d8_scaling_20261218/ENTROPY.md).
The piecewise analytic projector has bounded variation even at
these jumps. Its restriction changes by $O(\ell/J)$ in trace
norm under discretization. The covariance modes away from
zero and one have cardinality $O(\log\ell)$ for a fixed cutoff.
On their particle and hole spans the excitation probability
weighted over twists tends to zero by the preceding density
bound times $\ell$. Entropy continuity on these modes and the
minority-occupation bound on the remaining modes therefore give
the same logarithmic coefficient. That argument requires evenness
and translation, with no number symmetry. Dividing by two and
using (3) proves (1).

## Gibbs states and limits

At $x=T/\Delta\le1$, the centered spin log trace is at most
$C(1+Jx+1/(Jx))$ by the excitation count and parity cost above.
For moving $g$ one may use $X_0$ and add $C Jg^2/x$. The Gibbs
excess energy is at most $F_0-F_{2T}$ for the full physical
free energies, by the Gibbs variational principle. Use the
finite-ring trace bounds before the thermodynamic limit in
[the pressure proof](THERMAL.md) and the perfect upper trial.
The resulting excess in band units per cell is at most
$C(\xi/g^4+x^2+J^{-2})$, with an additional $C g^2$ in the
moving case. Here $x/J\le(x^2+J^{-2})/2$ and the exponential
mask term is $O(x^2)$ for small $x$. This proves the stated
Gibbs version. For thermodynamic limits, choose finite compatible
approximants at each fixed coupling and interval length with
vanishing entropy discrepancy. There is no upper bound on $J$.

## Provenance

Codex GPT-6, 2026-12-19. Analytic proof. The block determinant
formula was checked against the linked paper. No independent
review of the application.
