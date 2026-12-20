# Reconstructing the actual interval from a single angular law

**[Proved in trace norm.]** Use [the hypotheses and measurement
of (LP1)](FLUCT_PHASE_COST.md), including $t\to0$ and
$|k|=O(\lambda)$ with no positive lower bound. One measured
angle law $\nu\,du$ suffices for the entire actual interval
state up to $o(1)$ in trace norm. This includes off-diagonal
count blocks at zero tilt. The law itself need not converge.

Use the [total-count register (FR1)](FLUCT_REGISTER.md),
in the same moving gauge for state and measurement. In
the notation of [the number-resolved theorem](FLUCT_STATE.md)
put $x_j=(j-Zpl)/\sqrt Z$ and let
$$
 B_j= Z^{-1/4}\varphi_V(x_j)^{1/2}\sigma_{x_j}^{1/2},\quad
 \nu_d=\int e^{id\theta}\nu(\theta)\,du,\qquad j=0,1,\ldots .
$$
Here $B_j$ is Hilbert-Schmidt on the local excitation factor.
Use the following positive matrix of blocks on the register
and this factor,
$$
               \mathcal R(\nu)_{jk}=\nu_{j-k}\,B_j B_k .        \tag{LR1}
$$
In the register representation the physical state is
$$
            \rho_I=\mathcal R(\nu)+(1-a_\nu)
                   |0,\mathrm{vac}\rangle\langle0,\mathrm{vac}|
                       +o_1(1),                                 \tag{LR2}
$$
where $o_1(1)$ denotes trace norm error. In strict occupation
one can omit the vacuum term. The formula uses actual
parameters in the Gaussian terms. For a physical reconstruction
project to the image of (FR1) and then to the embedded qubits
and normalize. Since the original state is in that image,
this costs $o(1)$ by (LR2). The same formula holds in the
rotated gas, projecting then to the corresponding image.

## Comparing the two angles

Assume first that the occupied weight stays bounded below.
Work in the rotated gas. The two measured modes are a fixed
local one as in (LP1) and its distant translated copy in
(FR2). We show
$$
          \int|\mu-\nu/a_\nu|\,du=o(1),                         \tag{LR3}
$$
without correcting an unknown rotation between them.

First, each of the two normalized local filtered laws
changes by $o(1)$ in variation under rotations by at most
$M/\sqrt Z$ for fixed $M$. This follows from (LS1) of
[the small rotation proof](FLUCT_SMALL_ROTATIONS.md)
on an interval enclosing the mode. Indeed, with the
occupied projection on this interval the law changes
only by $o(1)$ from the normalized filtered law. For
this comparison the projection may be imposed first
on a larger parent containing the mode and interval.
The probability of disagreement is $O(1/Z)$ by (FL3).
The angle measurement is local. After tracing the
exterior its law on the complementary label has filtered
mass $O(1/Z)$ by the [radial estimate](FLUCT_ANGLE.md#amplitude-and-branch-selection).
Cross terms cost at most the square root of this mass
times a bounded constant by Cauchy-Schwarz, also in
integrated variation. Alternatively first pinch the
two labels using a disjoint classifier as in (LP1).
Translation covariance gives the same uniformity for
the translated copy, since rotating an entire law
preserves its translation modulus.

Now project onto the common occupied parent in (FR2) of
slowly growing scaled length comparable to $R$, without
dephasing. Measure the two disjoint modes coherently in
this state, retaining both unfiltered angles. These
marginals agree with the two normalized filtered laws
up to $O_R(Z^{-1/2})$ by [the parent comparison](FLUCT_REGISTER.md#producing-a-slowly-varying-vector).
In particular the remote marginal is $\mu$.
The mean squared difference of their complex outcomes
is at most $C_R$. Indeed the translated discrete modes
have identical sums, so their difference is perpendicular
to the parent constant. Its occupation is bounded by
(FL3), and the coherent measurement adds the squared
norm of the difference. Each radius is at least
$c\sqrt Z$ except with probability $O_R(1/Z)$ by the
same radial estimate for a small fixed $c>0$. The expected
circular distance of the angles is therefore at most
$C_R/\sqrt Z$.

Convolve both marginal laws with a uniform arc of width
$M/\sqrt Z$. The smoothed variation distance is at most
$C_R/M$ by this coupling and the variation distance of
two shifted uniform arcs. Choose $M\to\infty$ slowly enough
to preserve the first rotation estimate and then
$R\to\infty$ sufficiently slowly compared with $M$.
Removing the smoothing proves (LR3).

## Averaged box pinching

For a normalized angle density $q$, (LR1) is the integral
with weights $q\,du$ of the rank-one operators of
$$
       \sum_j e^{ij\theta}|j\rangle |B_j\rangle\rangle ,
$$
followed by tracing the auxiliary copy of the excitation
factor. Here vectorization uses the conjugate Hilbert
space on that copy, so the reduced cross block is
$B_j B_k^*=B_j B_k$. The squared norm of the vector is
$\sum_j Z^{-1/2}\varphi_V(x_j)=1+o(1)$. This proves
positivity and a trace norm Lipschitz bound in the
mass norm of the density, with constant $1+o(1)$.

Use count boxes of width $L=\lfloor\sqrt Z/g\rfloor$
averaged over their shifts. For the occupied state their
pinching costs $o(1)$ in trace norm by (LS1) and the
angular kernel bound in [the pinching proof](FLUCT_SMALL_ROTATIONS.md#pinching-the-count).
Explicitly at fixed $g$ the mass outside $|\theta|\le D/L$
is at most $C/D$, and on the remaining arc (LS1) applies.
Then increase $g$ sufficiently slowly. The **same** holds
for $\mathcal R(\nu/a_\nu)$ by the angular translation
modulus above and the Lipschitz bound. Choose $R$ in
(LR3) slowly enough also to have $C_R/g^2\to0$ for (FR2).

For any shift use the projected approximation of (FR2).
In a box $B$ write
$|\theta,B\rangle=L^{-1/2}\sum_{j\in B}e^{ij\theta}|j\rangle$,
including padded positions. By replacing the demodulated
vectors in (FR2) with their box means, the pinched state
is within $o(1)$ in trace norm of
$$
 \int\sum_B|\theta,B\rangle\langle\theta,B|\otimes
                   \sum_{j\in B} M_j(\theta)\,du .
$$
Indeed the integrated squared vector cost is at most
$C_R L^2/Z=o(1)$ by telescoping. The reduced diagonal
sum within each box changes by at most the corresponding
summed trace error, as in [the register calculation](FLUCT_DEPHASE.md#recovering-the-diagonal-state-inside-a-count-interval).
By the second line of (FR2) replace $M_j(\theta)$ by
$\mu(\theta)M_j$. Equations (LR3) and (FQ2) now give
the same expression with
$(\nu(\theta)/a_\nu) B_j^2$ in place of $M_j(\theta)$.
The normalized projected approximation has the same
diagonal limit by trace contraction. In the coexistence
case the Gaussian tail past the occupied threshold on
the low side vanishes, since the two densities stay
separated.

This is also the box approximation of
$\mathcal R(\nu/a_\nu)$. In fact the summed squared
Hilbert-Schmidt error of replacing the $B_j$ by their
box means tends to zero. On a compact range of $x_j$
use $L/\sqrt Z\to0$ and continuity of
$\varphi_V(x)^{1/2}\sigma_x^{1/2}$ in Hilbert-Schmidt
norm. Trace continuity from (FQ1) implies this square
root continuity, for example by operator norm continuity,
weak convergence against finite-rank tests and convergence
of squared Hilbert-Schmidt norms. Outside compact ranges
use the uniform Gaussian tails, enlarging the compact
range by one before estimating boxes meeting its ends.
The same vector argument thus applies. All errors are
uniform in the box shift. Averaging and undoing the
two negligible pinchings proves the occupied conclusion.

## Returning to the actual qubits

Near coexistence pinching the two local labels has
vanishing trace cost by the disjoint classifier argument
of (LP1). The vacuum component converges in weighted trace
norm to vacuum times its weight, since even its averaged
state does by (FQ2) and $t\to0$, and the vacuum projection
commutes with averaging. For vanishing occupied weight
drop that component in both formulas by its trace.
The mass $a_\nu$ agrees with the occupied probability up
to $o(1)$ by the radial estimates. Finally the same
formula transfers under [the local physical comparison](FLUCT_FIELD.md#transfer-to-physical-counts),
which preserves the measured laws up to vanishing mass
error in the moving gauge. This proves (LR2). An absolute
entropy estimate at growing dimension needs separate
control, supplied by (LP1).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
