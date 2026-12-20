# A fixed nonzero scaled tilt suffices for the full qubit state

**[Proved in trace norm.]** Use [the physical qubit hypotheses](FLUCT_FIELD.md)
with $|k|\le C\lambda$, strict occupation or near attractive
coexistence, and
$$
           K=\frac{|k|Z^{3/2}}{\lambda},\qquad
                         \liminf K>0 .                           \tag{LT1}
$$
Then on every interval of fixed positive scaled length
$l$ at mesh $\lambda/Z$, the **actual** state obeys the
[number-diagonal approximation (FQ2)](FLUCT_STATE.md),
including at zero temperature. Thus the earlier condition
$K\to\infty$ can be weakened for trace norm. This argument
alone gives no rate for the entropy when $K$ stays finite.

It suffices to treat $t\to0$, since positive limiting
temperature is covered by [the thermal comparison](FLUCT_ENTROPY.md#temperature-and-vacuum).
In the moving gauge work before the local physical transfer.
For positive limiting occupied weight use a mode as in
[the angular transport calculation](FLUCT_ANGLE.md#transport-of-the-angle).
We show the stronger estimate on its law
$$
           K\int |\nu-a_\nu|\,du=o(1)                          \tag{LT2}
$$
for these sequences. This step does not need the lower
bound in (LT1). By [(LR1)–(LR2)](FLUCT_RECONSTRUCT.md),
once the angle law tends to uniform in mass norm, only
diagonal count blocks are needed. For vanishing occupied
weight the claim follows from vacuum convergence directly.

## An angular velocity with no leading bias

Use normalized cell averages of the translates $h_y$ of
a fixed real smooth mode $h$ with $\int h>0$, for $0\le y\le2$.
Measure all modes of a fixed scaled parent coherently as
in (FA2), **without** a parent projection. Write $z_y$ for
the complex projection on $h_y$, $z'_y$ for its derivative,
$r_y=|z_y|/\sqrt Z$ and $\varphi_y=\arg z_y$. With $\chi$
the radial filter, put
$$
        G_y=\sqrt Z\,\chi(r_y)\operatorname{Im}(z'_y/z_y),
$$
zero wherever the filter vanishes. Then
$$
 \sup_{0\le y\le2}\,
 \sup_{\|f\|_\infty\le1}
             |\mathbb E[G_y f(\varphi_y)]|=o(1).                 \tag{LT3}
$$

First, $\mathbb E|z'_y|^2\le C$ uniformly also without the
projection. On the low-count parent this is (FA2), and
above cutoff the entire count first moment is bounded
by (FL3). The derivative vectors have bounded norms.
Thus $G_y$ may be clipped to $[-D,D]$ with mean absolute
error $O(1/D)$, since the filter is supported away from
zero. Also $r_y$ lies in a plateau of $\chi$ except on
probability $O(1/Z)$, using both the plateau one and
the plateau zero. This follows from [the radial estimates](FLUCT_ANGLE.md#amplitude-and-branch-selection),
which concern number-invariant tests, with the high
parent tail of probability $O(1/Z)$. Choose the plateaux
with fixed margins.

Use a fixed sample containing all these modes and derivatives.
For the clipped statistic, conditional on the occupied
sample label, its mean tends to zero. Indeed its measurement
defines a bounded number-invariant operator, odd under
complex conjugation in real site coordinates. Simultaneous
phase rotation of the outcomes leaves the statistic fixed.
Conjugation of the coherent measurement conjugates all its
outcomes since the modes are real. The number-averaged
occupied state is within vanishing trace norm of a real
state by (FQ2). Its real Gaussian displacements and the
absence of a cross term between the two quadratures in
(FQ1) give conjugation invariance, also after reversing
the real occupation isometry. This test works uniformly
over the bounded family. At coexistence the vacuum label
contributes $o(1)$ even with the factor $f$, by the
radial estimate. The two labels may be pinched first at
$o(1)$ trace cost by the disjoint classifier proof in
[(LP1)](FLUCT_PHASE_COST.md#reducing-the-upper-bound-to-count-boxes).

For clarity, the mean-zero claim still needs independence
from $f(\varphi_y)$ to imply (LT3). Convolve $f$ by a uniform
arc of width $M/\sqrt Z$ to obtain $f_M$. In the occupied
sample the change of the clipped expectation is $o(1)$
for fixed $M$, uniformly in $f,y$, by [small rotations (LS1)](FLUCT_SMALL_ROTATIONS.md).
Indeed the clipped factor is rotation invariant and the
measurement just shifts its angle argument. Choose $M$
increasing sufficiently slowly. Measure also the remote
coherent angle $\theta$ of (FR2), outside the sample.
Use its occupied parent projection with scaled size $R$
tending to infinity sufficiently slowly. The mismatch
cost is $O_R(Z^{-1/2})$ in trace norm. As in
[the two-angle comparison](FLUCT_RECONSTRUCT.md#comparing-the-two-angles),
$$
              \mathbb E\,\operatorname{dist}(\theta,\varphi_y)
                       \le C_R/\sqrt Z .
$$
The same proof works uniformly for the cell averages at
nonlattice $y$. Their integrals differ from that of the
remote mode by $O(\lambda/Z)$ from normalization, so the
constant projection of the difference costs $o_R(1)$
in mean square. Both radii have the same positive leading
amplitude. The Lipschitz bound $2\sqrt Z/M$ for $f_M$
allows replacement by $f_M(\theta)$ with vanishing cost
when $C_R/M\to0$.

Now the second line of [(FR2)](FLUCT_REGISTER.md) gives
independence up to $o(1)$ of this bounded remote statistic
and every bounded local number-invariant operator, in
particular our clipped factor. This uses the angle
jointly with all the local diagonal blocks. The local
mean tends to zero as proved above. Removing the clip
after the limit proves (LT3).

## Transport with the bias removed

Choose the angular sign so translation through $y$ at
multiples of $4\lambda/Z$ rotates the law by $\kappa y$,
$\kappa=|k|Z/\lambda$. Let $L$ be such a multiple between
one and $1+4\lambda/Z$. For a smooth mean-zero circle
test $f$ with $\|f\|_\infty\le1$ choose a bounded periodic
primitive $F$ with $\|F\|_\infty\le2\pi$. The expectations
of $\chi(r_y)F(\varphi_y-\kappa y)$ at the two ends
of $[0,L]$ are **equal** by exact covariance. Differentiate,
integrate in $y$ and multiply by $\sqrt Z$. The radial
term costs $o(1)$ since
$\sqrt Z|r'_y|\le |z'_y|$ and $\chi'$ vanishes off
probability $O(1/Z)$. The raw angular derivative term
costs $o(1)$ by (LT3) with the test shifted at each $y$.
The cutoff removes singularities at zero. It follows that
$$
  K\left|\frac1L\int_0^L
       \mathbb E[\chi(r_y) f(\varphi_y-\kappa y)]\,dy\right|=o(1)
$$
uniformly over these tests.

On the translation mesh each expectation equals $\int f\nu\,du$.
At intermediate points use a one-particle rotation between
the phase-adjusted modes at distance at most $4\lambda/Z$.
Their norm difference is $O((1+\kappa)\lambda/Z)$.
A unitary within a constant times this distance of
identity suffices by rotating in their span. On $j$
particles the squared change of a unit vector is bounded
by $C j(1+\kappa)\lambda/Z$ by telescoping and the trivial
norm bound two. The parent mean count is $O(Z)$, so
the change of expectation is $O(\sqrt{(1+\kappa)\lambda})$.
Even multiplied by $K=O(Z^{3/2})$ this vanishes.
Thus $K|\int f\nu\,du|=o(1)$. Smooth tests approximate
the sign of $\nu-a_\nu$ in the finite measures, after
subtracting the test mean and allowing a factor two.
This proves (LT2) and hence the trace conclusion. The
[local physical comparison](FLUCT_FIELD.md#transfer-to-physical-counts)
is power-small in $\lambda$ and preserves the conclusion.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
