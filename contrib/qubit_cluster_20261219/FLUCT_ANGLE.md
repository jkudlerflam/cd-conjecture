# Phase of a smooth qubit mode at small tilt

**[Proved.]** Use [the physical qubit hypotheses](FLUCT_SPIN.md)
with an occupied branch available, in the moving gauge.
Work also in the rotated gas before number averaging, whose
translations by four sites are covariant under number phase
of angle $\pm4k$. The proof uses only this covariance and
the estimates (FL3), (WT1). Put
$$
 \delta=\lambda/Z,\qquad
 \kappa=|k|/\delta,\qquad \epsilon_0=1/(\kappa\sqrt Z).
$$
Suppose $\epsilon_0\to0$. Fix a real smooth compactly supported
unit vector $h$ on the line with $c=\int h>0$. Use its
normalized cell averages at mesh $\delta$ for a boson
annihilator $b_h$. Measure the coherent-state distribution
in this single mode, i.e. the outcome $z$ has density
$\langle z|\rho_h|z\rangle/\pi$ in the complex plane.
Weight it by
$$
               \chi(|z|/\sqrt Z)=\eta(|z|/\sqrt Z)^2
$$
for a smooth $0\le\eta\le1$ supported in a fixed compact
subset of $(0,\infty)$ and equal to one on a neighbourhood
of all $c\sqrt p$ in the occupied parameter set.
Write $\nu$ for the resulting angle sublaw, with density
relative to normalized circle measure $d\theta/(2\pi)=du$,
and $a_\nu$ for its mass. Then
$$
 \begin{aligned}
 a_\nu &=a+O(Z^{-1/2}),\\
 \int |\nu-a_\nu|\,du &\le C(\epsilon_0+Z^{-1/2}),\\
 \int \nu\log(\nu/a_\nu)\,du&=o(1)
             \quad\text{if }\epsilon_0^2\log Z\to0 .           \tag{FA1}
 \end{aligned}
$$
As usual use zero for zero mass. In particular the angular
variation conclusion requires only $|k|Z^{3/2}/\lambda\to\infty$.
Uniformity under translation of the mode follows by covariance.
This is a phase measurement in the zero-or-one boson embedding,
not a choice of a symmetry-broken vacuum.

## Amplitude and branch selection

Use a fixed larger parent as in (FL3) including a full unit
of scaled displacements of the support. Temporarily project
the state to $N\le C_1 S$ without renormalizing. This costs
$O(Z^{-1/2})$ in trace norm by (FL3) and purification.
For the radial outcome all measurements commute with $N$.
On $D'$ the weighted mean of
$(|z|-c\sqrt{pZ})^2$ is bounded. To see it, use the
orthogonal decomposition of the normalized mode into the
parent constant and a residual. Its squared overlap $r$
is $c^2/(SJ_1\delta)+O(\delta)$ by cell approximation.
The [two-mode imbalance argument](ROOT_COUNT.md#no-concentration-of-the-occupied-mass-on-a-few-counts)
applies to the number $n_h$ of this **one** mode as well.
Indeed choose the second basis vector in the plane of
the mode and the parent constant, counting all remaining
modes in the complement. Thus
$\mathbb E[(n_h-rN)^2;D']\le C Z$, and (FL3) bounds
$\mathbb E[(n_h-c^2pZ)^2;D']$ by the same order.
Here $S J_1\delta=(S/Z)(1+O(\lambda))$.
Conditional on the mode number in this radial measurement,
$|z|^2$ has density $e^{-u}u^{n_h}/n_h!$ on $u\ge0$
by expansion of a coherent vector. Its additional mean
shift is one and its variance $n_h+1$. Divide the squared
deviation by $c^2 p Z$ to obtain the amplitude bound.
On the low component $\mathbb E[|z|^2;N\le c_1S]\le C$
by the count mean there. Consequently the radial filter
on these two components disagrees with the occupied label
on mass $O(1/Z)$. This proves the first line.

## Transport of the angle

By changing the sign of the angle if necessary assume the
motion of the law at multiples of four sites is through
positive angles $\kappa y$ at scaled displacement $y$.
Choose $L$ a multiple of $4\delta$ in $[1,1+4\delta]$.
Couple the outcomes of all displaced modes $h_y$, $0\le y\le L$,
by measuring the coherent-state distribution of all parent
modes in the projected state. This is legitimate because
this measurement is basis covariant and its marginal on any
unit vector is the one-mode measurement, by coherent-state
factorization and the resolution of identity. Denote the
complex linear projections by $z_y$ and put
$r_y=|z_y|/\sqrt Z$, $\theta_y=\arg z_y-\kappa y$.
Expectations below include the mass of the projected state.
Uniformly on this interval,
$$
                        \mathbb E|z_y'|^2\le C.                  \tag{FA2}
$$
Indeed $h_y'$ has bounded norm. Its overlap with the parent
constant is $O(\delta)$ since the integral before normalization
is constant and the derivative of the projected norm is
$O(\delta)$ by smooth approximation. The coherent measurement
second moment is the ordinary mode occupation plus the
squared norm of the test vector, so (FL3) proves (FA2).

Let $\bar\nu$ be the average over $y$ of the $\chi(r_y)$-weighted
law of $\theta_y$ and $\bar a$ its mass. At lattice displacements
in $4\delta\mathbb Z$ each such law differs from $\nu$ in
mass norm by $O(Z^{-1/2})$. Between grid points it differs
from the preceding grid law by at most $C Z(1+\kappa)\delta$.
Indeed the normalized one-particle vectors, including the
rotation, differ by $O((1+\kappa)\delta)$. There is a unitary
between them this close to identity in norm by rotating
in their span and adjusting a phase. Its second quantization
through the parent cutoff differs from identity by at most
the cutoff times this error by telescoping tensor powers.
Measurement does not increase trace distance.
Since $\kappa=O(Z)$, $\|\bar\nu-\nu\|_1=O(Z^{-1/2})$.

Take a smooth periodic test $f$ and a periodic primitive
$G$ of $f-\int f\,du$ with $\|G\|_\infty\le C\|f\|_1$.
Integrate the derivative of $\chi(r_y)G(\theta_y)$.
Its end expectations differ by at most
$C\|f\|_1/\sqrt Z$ by the exact covariance before projection.
The radial derivative has expected absolute value bounded
by $C\|f\|_1/\sqrt Z$ using (FA2). On the filter support
the angular derivative is $-\kappa$ plus an error bounded
by $C|z_y'|/\sqrt Z$. The integrand vanishes in a neighbourhood
of $z_y=0$, so no phase choice at zero is needed.
Cauchy-Schwarz and division by $\kappa L$ give
$$
 \left|\int f(\bar\nu-\bar a)\,du\right|
       \le C\epsilon_0\left(\|f\|_1+
                    \left(\int |f|^2\bar\nu\,du\right)^{1/2}\right).
                                                                    \tag{FA3}
$$
Both angle densities are bounded by $C Z$, since the radial
range has area $O(Z)$ and the planar density is at most
$1/\pi$. Thus (FA3) extends to bounded measurable tests.
Taking a sign gives the variation claim.

For $E=\{\bar\nu>2\}$ use its indicator. Since $\bar a\le1$,
the left side is at least half the mass of $E$, and the
right side at most $C\epsilon_0$ times the square root
of that mass. Hence $\int_E\bar\nu\,du=O(\epsilon_0^2)$.
Its contribution to $\int\bar\nu\log\bar\nu$ tends to zero
under the extra logarithmic hypothesis. On the complement
use uniform continuity of $x\log x$ on $[0,2]$ and variation
convergence. Replacing $\bar\nu$ by $\nu$ costs
$O(Z^{-1/2}\log Z)$ by the density cap and their mass norm,
using $|x\log x-y\log y|\le C b(1+\log(CZ)+|\log b|)$
for $b=|x-y|>0$ and integrating (use concavity of
$-b\log b$ on $b\le1$). This proves (FA1).

The same estimates hold on physical intervals after the
moving gauge. Use the [power-small local trace comparison](FLUCT_FIELD.md#transfer-to-physical-counts)
and the angular density cap. The calculation never assumes
number averaging of the state, which would itself make
the angular statement automatic.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
