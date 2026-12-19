# First shared momentum of the two spin parities

**[Proved.]** Use [the spin momentum hypotheses](MOMENTUM.md)
with $n$ positive angles satisfying [both bounds (10)](CURVE.md).
Let $E_{\rm meet}(J)$ be the smallest energy window above
the spin ground that contains **both** an even state and
an odd state of the same cell momentum. Then
$$
                   E_{\rm meet}(J)=J^{-n/(n+2)+o(1)} .          \tag{11}
$$
This holds along all long rings at almost every parameter
of the [single five-state schedule](CURVE.md), or at almost
every allowed triple, for the leading free reference.
Below $J^{-n/(n+2)-\delta}$, for any fixed $\delta>0$,
the charge and signed oscillator labels are separated
even within each parity for all sufficiently large $J$.
Above $J^{-n/(n+2)+\delta}$ a parity-changing transition
is kinematically possible. This last statement concerns
momenta alone and does not assert a particular form factor.

## Lower bound

Write $H=(1+JE)^{1/2}$. If a collision of distinct charges
occurs with $E=o(1)$, (7)–(8) and the first bound in (10)
give, for any $\epsilon>0$,
$$
                c_\epsilon H^{-n-\epsilon}
                              \le C H^2/J .
$$
Thus $E\ge c'_\epsilon J^{-(n+\epsilon)/(n+2+\epsilon)}$
for large $J$. For equal charges, distinct oscillator
totals cannot collide by (6)–(7). This proves the lower
bound and the separation assertion.

## A uniform covering estimate

Put $\theta=k/(2\pi)$. For each fixed $0<\rho<1$ and
all sufficiently large integers $H$, the points
$$
           2m\cdot\theta\bmod 1,\qquad |m|_\infty\le H
$$
come within $h=H^{-n+\rho}$ of every point of the circle.
Here is a proof using the second bound in (10).

Choose each coordinate of $m$ as the sum of $b$ independent
uniform integers on $[-\lfloor H/b\rfloor,\lfloor H/b\rfloor]$,
independently across coordinates. For a nonzero frequency
$l$, one geometric sum in a maximizing coordinate bounds
the Fourier coefficient of the point distribution by
$$
     \min\{1,C_b/(H\operatorname{dist}_\infty
                                    (2l\theta,\mathbb Z^n))\}^b .
$$
For $|l|\le H^{n-\rho/2}$ choose $\epsilon>0$ small so
$1-(n-\rho/2)(1/n+\epsilon)>0$. The coefficient then
decays as $O_b(H^{-c b})$ for some $c>0$, so the sum
over these nonzero frequencies tends to zero for large
fixed $b$. Smooth by a nonnegative bump of integral one
on $[-h,h]$, rescaled from a fixed smooth compactly
supported bump and periodized. Its Fourier coefficients
are bounded by $C_M(1+h|l|)^{-M}$ by integration by
parts. Their absolute tail above $H^{n-\rho/2}$ tends
to zero for large fixed $M$. The smoothed density is
therefore $1+o(1)$ uniformly, proving coverage.

## Upper bound with the parity constraint

On each mesh take a consecutive sea with the required
parity and $z=y+O(1)$, changing one edge by one if
necessary. These physical states have energy $O(1/J)$
above the common spin ground by the [sea estimate](../d7_torus_20261219/OFFSETS.md#energies-and-the-full-trace).
Use the covering estimate with
$H=\lceil J^{1/(n+2-\rho)}\rceil$. Keep the odd sea
fixed and displace the even sea by $z\mapsto z+2m$.
Such displacements preserve physical parity, use only
the crossing patches and cost $O(H^2/J)$ since $H=o(J)$.
By (6) the change of momentum is
$$
                       2m\cdot k+O(H^2/J).
$$
Choose $m$ to approach the difference to the odd momentum.
The residual modulo $2\pi$ is $O(h+H^2/J)=O(H^2/J)$.
Both momenta are exact spin momenta on the same ring, so
the residual is **exactly** an integer multiple of $2\pi/J$
with integer of size $O(H^2)$.

Realize the correcting number of oscillator boxes in the
even sea on a branch of the needed slope sign. Both signs
occur. Moving the last occupied mode along increasing energy
by that many slots leaves its patch charge and spin parity
unchanged and corrects the momentum exactly. The move is
inside the patch since $H^2=o(J)$, and costs $O(H^2/J)$
by smoothness. This gives
$E_{\rm meet}\le C_\rho J^{-(n-\rho)/(n+2-\rho)}$.
Taking $\rho$ and $\epsilon$ arbitrarily small proves (11).

Codex GPT-6, 2026-12-19. Analytic proof with the metric
input of [the curve calculation](CURVE.md). No independent
review.
