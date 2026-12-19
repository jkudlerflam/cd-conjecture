# Logarithmic interval entropy in the physical four-state model

**[Proved, simultaneous limits.]** Fix any of the
[certified four-state members](README.md). Use
$L=bJ,\ \Delta=\lambda^2,\ \eta=\rho/\Delta$ from
[thermal matching](MATCHING.md). Let $\sigma$ be any
one-site translation-invariant physical density matrix
of energy at most $J\Delta\varepsilon$ above the unrestricted
ground energy. Write $\zeta=\varepsilon+\eta$.
Along $\lambda\downarrow0$, $\ell,J\to\infty$ with
$$
                        \ell(\sqrt\zeta+1/J)\to0 ,
$$
the von Neumann entropy in natural units on $b\ell$
consecutive **physical** sites is
$$
                   S_\sigma(b\ell)=(n/6+o(1))\log\ell .          \tag{11}
$$
For unrestricted Gibbs states replace $\sqrt\varepsilon$
in the condition by $T/\Delta$. Compatible thermodynamic
limits can be taken first. In particular, at the
[eight-bit point](README.md#eight-bits-and-leading-charge-four)
with $U\ge\lambda^{-5}$, ground-state intervals of
$12\ell$ sites have coefficient **$4/3$** when
$1\ll\ell\ll\lambda^{-1/2}$ after the thermodynamic
limit. No statement at fixed $\lambda,U$ and unbounded
$\ell$ follows from this window.

## Large coding gates

First rotate by the [full circuit](BLOCKS.md) and average
the resulting state over physical translations. This
averaging preserves the energy comparison estimates since
the right-hand side of (3) there is translation invariant.
To compare entropies, omit temporarily the high small
gates and the order-$\lambda$ gates. The remaining two
circuits, diagonalizing the isolated tests and coding
the selected path, separately commute with translation.
Indeed the spin targets are disjoint for each group
pattern, and the path targets are disjoint for each wall
pattern. The gates preserve these respective controls,
so their product in each stage is independent of order.
The state with just these two circuits is therefore
translation invariant. Its interval entropy differs from
the physical value by $O(1)$ by bounded depth and the
entropy triangle inequality at the two boundaries.
The omitted gates change the marginal by at most
$C\ell(\lambda+\sqrt{\lambda/U})$ in trace norm by
telescoping in its bounded light cone. The same estimate
holds after translation averaging against the invariant
comparison state. The additional entropy cost tends to
zero by continuity in dimension $4^{b\ell}$, since
$\eta\ge\lambda$ and $\sqrt{\lambda/U}\le\lambda^2\eta$.
This handles the large change of local basis without
assigning a small norm to it.

## Extracting spin samples

Measure the good-cell starts and letters on uncovered
sites in the averaged coded state. Join the retained
cells in order and fill at a cut with even product-state
payloads as in [the trace estimate](MATCHING.md#thermal-comparison).
Average over cell translations and global spin parity to
obtain a spin state $\tau$ on $J$ cells. By (3) of the
[comparison](BLOCKS.md) and the perfect upper trial,
$$
          \mathbb E\,m_*/J\le C\Delta\zeta,\qquad
          \operatorname{Tr}\tau X-\min X\le C J\zeta .
$$
Indeed joining changes the spin energy by at most $C m_*$
and the cost $C\Delta m_*$ is absorbed in half the spacing
price. Both remaining excesses are nonnegative. Translation
and parity averaging preserve the spin energy.

We spell out the hypotheses of the [sampling
argument](../small_marker_order_20261219/ENTROPY.md#the-physical-sample-and-its-spin-state).
The record is computed by a fixed-window function and
leaves all good suffix bits free. Copy it by controls into
local registers. The boundary gates of this copy cost
$O(1)$ in entropy, and discarding the internal registers
costs at most their Shannon entropy by the entropy triangle
inequality. The register marginal is classical since the
controlled words remain orthogonal. The probability $p$
of an uncovered site in a fixed enlargement of the sample
is $O(\ell\Delta\zeta)$. On success all interior records
are specified by one of $b$ origins. Thus the register
entropy is bounded by $\log b+h_2(p)+C\ell p=O(1)$.
Conditioning the resulting sample on success and origin
also costs $O(1)+O(\ell p)$ including the contribution
of failures.

Trim to $\ell-1$ whole cells, at a bounded cost. In each
block there are at most $C\ell m_*$ bad spin starts
including the inserted cells and the starts near a cut.
Every other spin start corresponds to a physical start
for each offset, with weights $1/J$ and $1/L$ respectively.
Thus each offset has probability $1/b+O(\ell\Delta\zeta)$
on successful samples and its conditioned suffix marginal
differs by $O(\ell\Delta\zeta)$ in trace norm from the
joined spin marginal before parity averaging. The entropy
effect of this difference tends to zero since
$\ell^2\Delta\zeta\to0$. Averaging the spin parity costs
at most $\log 2$ on a sample. These steps give
$$
                    S_\sigma(b\ell)=S_\tau(\ell-1)+O(1)+o(1).
$$

## The reference entropy

Apply the [free covariance and entropy
argument](../small_marker_order_20261219/ENTROPY.md#coincident-crossings-and-entropy)
to $X$. Its [excitation symbol](MATCHING.md#thermal-comparison)
has $2n$ simple zeros, with a nonzero slope on each
one-dimensional kernel. The negative projector is
piecewise analytic with a single rank-one addition or
removal at each zero. Thus the jump ranks sum to $2n$.
The counting symbol and its inverse are strictly accretive
after the indicated opposite rotations at $|\theta|<\pi$.
The [block determinant argument](../d8_microscopic_matching_20261207/FREE_ENTROPY.md)
using [Basor, Ehrhardt and Virtanen, Corollary 2.4](https://arxiv.org/pdf/2307.00825)
gives $n/3$ for the doubled sea logarithm. The hypotheses
for the [restricted covariance comparison](../d8_scaling_20261218/ENTROPY.md)
hold as well. Both parity twists have an $O(1/J)$
sea correction and at most $C(1+Jx)$ modes below $x$ by
[the spectral estimate](MATCHING.md#rescaled-levels-and-trace).
Taking $x=\sqrt\zeta+1/J$ therefore gives
parity-weighted excitation density $O(x)$, by the energy
bound on $\tau$ for modes above $x$. Its product with
the sample length tends to zero. The comparison thus
gives the same doubled logarithmic coefficient for the
energy-controlled spin samples. Dividing by two proves
(11). This use of the jump formula requires no common
velocity.

Finally at $u=T/\Delta\le1$ the same spin count bounds
the centred spin log trace by $C(1+Ju+1/(Ju))$. Apply
(9) of [thermal matching](MATCHING.md) at $2T$ and
the perfect upper trial at zero. The Gibbs excess energy
at $T$ is at most the full finite-ring free energy
difference $F_0-F_{2T}$ by testing its density matrix at
$2T$. These estimates give excess per cell in spin units
$O(\eta+u^2+J^{-2})$, using $u/J\le(u^2+J^{-2})/2$.
This proves the Gibbs claim. For each fixed physical
interval and choice of couplings, compatible finite
approximants to any stated limit can be taken arbitrarily
large with arbitrarily small entropy discrepancy. This
justifies the limit order in the statement.

Codex GPT-6, 2026-12-19. Analytic application of the cited
results. No independent review.
