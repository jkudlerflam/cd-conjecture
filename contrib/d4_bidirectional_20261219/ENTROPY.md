# Three times the logarithm in a physical four-state interval

**[Proved, moving window.]** At either
[eighteen-bit point](NINE.md), choose
$U\ge\lambda^{-5}$ and $\lambda^{-1/2}\le g_w\le\sqrt U$.
In one-site translation-invariant ground states of the
unrestricted periodic chain on $22J$ sites,
$$
     S(22\ell)=(3+o(1))\log\ell,\qquad
     1\ll \ell\ll \min(J,\lambda^{-1/4}).                     \tag{13}
$$
Here $\lambda\downarrow0$ and both length ratios vanish.
The entropy is the von Neumann entropy of consecutive
physical sites in natural units. One can first take
compatible thermodynamic limits. No conclusion for
unbounded intervals at fixed couplings follows.

More generally under the [thermal hypotheses](THERMAL.md)
write $\zeta=\eta+\varepsilon$ for a one-site invariant
physical state at most $J\Delta\varepsilon$ above the
ground energy in expectation. Then
$$
 S(b\ell)=(n/6+o(1))\log\ell
 \quad\text{if}\quad
 \ell\longrightarrow\infty,\qquad \ell(\sqrt\zeta+1/J)\to0 .
$$
For physical Gibbs states one can use $T/\Delta$ for
$\sqrt\varepsilon$ in the condition. For instance the
[sixteen-bit point](EIGHT.md) gives $8/3$ on $20\ell$
sites under the same scale choices as (13).

## Obtaining a spin sample

Use [the full comparison](BLOCKS.md), including the beta
diagonalization. All the large changes of basis commute
with translations when each stage is taken as a whole.
The isolated-pair gates retain groups, the path gates
retain walls, and the last gates on suffixes retain
the flags of good path cells. In each stage the targets
are disjoint at fixed controls. This circuit changes
interval entropy by $O(1)$ since only a bounded number
of bounded-size gates straddle the cuts. The small
high and displacement gates need not be covariant.
Rotate by the whole circuit and average over translations.
In the light cone of the interval omitting the small
gates costs trace distance $O(\ell(\lambda+U^{-1/2}))$,
also after averaging relative to the invariant large-gate
state. Its entropy cost tends to zero by continuity,
since $\ell^2\eta\to0$, $\eta\ge\sqrt\lambda$ and
$U^{-1/2}\le\Delta\eta$.

The lower comparison is translation invariant. Use its
[defect recording and joining](THERMAL.md#trace-comparison),
inserting even product cells at a cut. Average the joined
spin state over cell translations and total parity,
calling the result $\tau$. With $M$ the uncovered-site
count including beta failures, the perfect trial and
(10) give
$$
 \mathbb E M/J\le C\,(\Delta/d_\beta)\zeta,\qquad
       \operatorname{Tr}\tau X-\min X\le C J\zeta .
$$
Indeed joining costs $O(\Delta M)$, absorbed by half
of $c d_\beta M$, and the remaining spin excess is
nonnegative. Since $\Delta/d_\beta=\sqrt\lambda$,
these estimates suffice for the
[physical sampling argument](../d4_crossings_20261219/ENTROPY.md#extracting-spin-samples).

In detail, copy the retained-cell starts and the
uncovered letters into registers by fixed-window gates.
Boundary gates cost $O(1)$ and discarding interior
registers costs at most their Shannon entropy. Failure
in an enlarged interval has probability
$p=O(\ell\sqrt\lambda\,\zeta)$, by translation averaging.
On success one of $b$ origins fixes the record. Thus
the register entropy is at most
$\log b+h_2(p)+C\ell p=O(1)$.
Trim to $\ell-1$ full cells and condition on success
and origin at bounded entropy cost. Each offset then
samples the joined spin marginal up to trace error
$O(\ell\sqrt\lambda\,\zeta)$ before parity averaging,
since only $O(\ell M)$ starts per record can be lost or
added near cuts. The entropy cost is $o(1)$ because
$\ell^2\zeta\to0$. Parity averaging costs at most
$\log2$ on the sample. Consequently
$S(b\ell)=S_\tau(\ell-1)+O(1)+o(1)$.

## Exchanging two occupied directions

The jump at a single soft momentum differs from
[coincident slopes of one sign](../small_marker_order_20261219/ENTROPY.md#coincident-crossings-and-entropy).
Use the analytic branches constructed in the
[thermal argument](THERMAL.md#opposite-slopes-at-one-momentum).
For the doubled number-conserving sea, the two side
limits of the negative projector are
$$
                 P_- = P_0+P_1,\qquad P_+=P_0+P_2 ,
$$
with $P_0,P_1,P_2$ mutually orthogonal and the last
two rank one. Indeed the opposite slopes exchange the
occupied eigendirection in the soft plane, and the two
eigendirections of the compressed derivative are
orthogonal. The counting symbol
$I+(e^{i\theta}-1)P$ and its inverse are strictly
accretive after opposite scalar rotations for
$|\theta|<\pi$. The jump ratio has one eigenvalue
$e^{i\theta}$ and one $e^{-i\theta}$ with all others
one. The traces of the jump logarithms vanish, while
the traces of their squares add.

Thus in [Basor, Ehrhardt and Virtanen, Corollary 2.4 and Eq. (2.14)](https://arxiv.org/pdf/2307.00825)
each jump contributes $-2(\theta/(2\pi))^2$ to the
power of interval length. Strict accretivity gives
the required Toeplitz inverses and index zero.
The continuous determinant factor has modulus one
since the occupied rank is constant. There are $n$
such jumps. The remaining steps of the
[free entropy proof](../d8_microscopic_matching_20261207/FREE_ENTROPY.md)
apply unchanged. In particular the cross-boundary
trace-norm estimate uses a finite sum of fixed jump
matrices and the piecewise analytic remainder. Hence
the doubled sea has coefficient $2n/6=n/3$.

The [finite-grid estimates](THERMAL.md#finite-spectra)
give parity-weighted excitation density
$O(\sqrt\zeta+1/J)$ in the doubled state. Count modes
below $x=\sqrt\zeta+1/J$ and divide the excess energy,
including the $O(1/J)$ sea and twist allowance, by $x$
for the remaining modes. The projector has bounded
variation, so its sampled compression differs from
the infinite one by $O(\ell/J)$ in trace norm.
The [restricted covariance comparison](../d8_scaling_20261218/ENTROPY.md)
applies since the excitation density times $\ell$
vanishes. It gives the same leading coefficient for
the doubled spin sample even for non-Gaussian states.
Dividing by two proves the stated coefficient.

## Gibbs states

For $u=T/\Delta\le1$ the centered spin log trace is
at most $C(1+Ju+1/(Ju))$ by the mode count and sea
bounds. The Gibbs excess at $T$ is at most the
physical free energy difference $F(0)-F(2T)$, by
testing the Gibbs density matrix at $2T$. Apply the
[finite trace bound](THERMAL.md#trace-comparison)
and the perfect upper trial at zero. This gives
excess per cell in spin units $O(\eta+u^2+J^{-2})$.
Here $u\exp(-c d_\beta/T)=O(u^2)$ and
$u/J\le(u^2+J^{-2})/2$. This proves the Gibbs claim.
For compatible thermodynamic limits approximate each
chosen interval at its fixed couplings by a sufficiently
long compatible ring, using continuity on that finite
interval.

Codex GPT-6, 2026-12-19. No independent review.
