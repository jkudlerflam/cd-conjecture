# Passing the quartet scale in the physical qubit

**[Proved.]** There exist fixed $a,d>0$ such that
the following holds for the [tilted bond](RESONANT_ANGLE.md).
Allow $\lambda\downarrow0$, $B=\log(1/\lambda)$,
$e^2=\lambda^3/B$, $k\to0$ and
$$
 \begin{aligned}
 \sin^2(2k)B&\le (1+d/2)q_*,\qquad
 H=h_c+\beta\lambda/B,\\
 0<\epsilon^2&\le\lambda^{3/2-d},\qquad
 \mu=E_1+\epsilon^2 s(k,H,0)+w\lambda^2/B,\qquad
 \tau=t\lambda^2/B .
 \end{aligned}
$$
Keep $\beta,w,t$ bounded and $t\ge0$. Use the scaled
physical pressure of (29), in the thermodynamic limit
first. At $H=h_c,z=0$ put
$$
         D(k)=X(k)-c_{\rm loc}(k,h_c,0)
$$
from [the moving quartet](MOVING_FOUR.md) and
[(26)](MOVING_ATOM.md). In particular $D(0)$ is
[certified](QUARTET_BOUND.md). Write $\Pi_0$ for the
actual pressure of the conserving gas $K_0$ of
[(29)](ANGULAR_SPIN.md), with excess $w\lambda^2/B$.
Then
$$
       \boxed{P_{\rm spin}-\epsilon^4 D(k)
                        =\Pi_0+O(e^2\lambda^a).}                \tag{42}
$$
Thus **even above** the scale $\epsilon^4\asymp e^2$,
when $\sin^2(2k)B\to q<q_*$, the left side divided by
$e^2$ has exactly the limiting supremum in (29) with
no additive term. Its density, entropy, coexistence and
[interval-state rules](DRESS_STATES.md) hold, as does
[thermal number diagonality](THERMAL_PHASE.md) for a
possibly smaller positive exponent. At large ratios
the subtraction uses the actual moving coefficient.
Only in a bounded-ratio limit does continuity alone
permit replacing $D(k)$ by $D(0)$.

The direct comparison (42) applies even at and a
little above $q_*$. No subcritical cubic formula
is assumed there. The exponents here are existence
bounds, with no claim that the allowed power gain
is optimal.

## A uniform coarse comparison

First use a scale $\Lambda$ with $B'=\log(1/\Lambda)$,
$E^2=\Lambda^3/B'$ and
$$
    \sin^2(2k) B'\le q'<q_*,\quad
    |H-h_c|=O(\Lambda/B'),\quad
    |\zeta|+\tau=O(\Lambda^2/B'),\quad \epsilon^2\le E ,
$$
where $\zeta=\mu-E_1-\epsilon^2 s(k,H,0)$.
We show a comparison error $O(E^2\Lambda^\alpha)$
for some $\alpha>0$ **independent** of the fixed
$q'<q_*$. Constants in big O may depend on $q'$.

Use (30) at this scale on all optimizing sequences
as in the proof of (29), including near optimizers
within $O(E^2)$. Write $U=(\epsilon^2/E)F(k)$.
The physical reduction compares to
$K_U=K_0+E A_{U;k}$ plus the local scalar to accuracy
$O(E^2\Lambda^{1/5})$ per site. Indeed the
[rate check](THERMAL_PHASE.md#enough-precision-on-the-microscopic-chain)
uses only (30), except that now the source and scalar
are both frozen at $H=h_c,z=0$ at the **same** $k$.
This costs $O(\Lambda)$ relative to $E^2$ by (26)
and the weighted triple estimate. The pressure
comparison also maps physical optimizers, after
the erasure and rotations without number averaging,
to $K_U$ near optimizers within this error. This
follows by keeping half the failure penalty and
using the reverse gas test as in (31). In particular
their mean failure count per site satisfies
$f=O(\epsilon^2 E^2\Lambda^{1/5})$.

Next apply both rotations in the proof of
[(37)](FOUR_RATE.md#finite-rotations-on-either-variational-test),
with the moving fibre $G(k)$ and (41). The
finite-test linear commutator at the actual parameter
differs from the moving one by $O(P(R)\Lambda)$
in coefficient sum since only $H-h_c,\zeta$ differ.
This has mean bounded by $C P(R)\Lambda\sqrt m$
in its pure column. All other errors in (37) have
the same powers of $\Lambda$ as before, using (30)
with $E$ and the uniform estimates of (39)–(41).
Consequently with $R=\lceil\Lambda^{-\nu}\rceil$
for fixed sufficiently small $\nu>0$, both tests
give
$$
 \Pi_U=\Pi_0+\epsilon^4 X(k)+O(E^2\Lambda^\alpha).
$$
Indeed take $\nu$ so that all finitely many polynomial
losses, including those in the interval comparisons
below, have $P(R)=O(\Lambda^{-1/8})$. Any sufficiently
small positive $\alpha<\min(1/5,\nu\delta)$ works by
(32),(41). Only the constants of (30) can deteriorate
on approach to $q_*$, since all other estimates are
uniform in a full neighbourhood of the microscopic
base point. This proves the coarse claim including
a map of physical optimizers to $K_0$ near optimizers
within $O(E^2\Lambda^\alpha)$.

## Changing scale

Choose $d>0$ small enough that $d<1/10$ and
$(1-d)(3+\alpha)>3$. Take $\Lambda=\lambda^{1-d}$.
Then $q'=(1-d)(1+d/2)q_*<q_*$ and
$\lambda^{3/2-d}/E=\lambda^{d/2}\sqrt{B'}\to0$.
The other coarse bounds hold with bounded constants.
Taking $a=(1-d)(3+\alpha)-3$ proves (42).
When $q<q_*$ use [the actual gas limit](ANGULAR_LAW.md).
Density and entropy follow by secants. The additional
subtraction is independent of $w,t$, and the derivative
of the original vacuum subtraction costs
$O(\epsilon^2)=o(\lambda)$.

The transformed states are now within $O(e^2\lambda^a)$
of the gas optimum at the **fine** scale, where (30)
holds again for $q<q_*$. The growing quartet rotation
has trace cost at most $C E(J+1)P(R)$ on
$J=O(1/\lambda)$ sites and changes mean density by
at most $CE P(R)$ by the commutator with $N$.
These are $o(1),o(\lambda)$ respectively. Separating
inside and outside unitaries, the crossing cost is
at most $CE P(R)$ in trace norm, hence $o(1)$ also
in entropy by continuity on $J$ spins. The earlier
rotations use the [long-interval estimates](ATOM_STATES.md#rotations-on-intervals-longer-than-the-inverse-pairing)
since $J\epsilon^2=o(1)$ and $J\sqrt{(J+1)f}=o(1)$.
The density bound can be propagated backwards through
those rotations by the square-root inequality there.
Thus the proof following (31) transfers unchanged.
Finally (38) uses the power $a$ for the pressure
accuracy. This establishes all the state assertions.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
