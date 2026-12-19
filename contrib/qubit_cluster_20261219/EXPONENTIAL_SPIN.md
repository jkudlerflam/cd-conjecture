# An exponentially small density in the unrestricted physical qubit

**[Proved.]** In the [tilted critical law](ANGULAR_LAW.md)
use the exact resonance $H=h_c$ with nonzero $k\to0$
and the atomic chemical potential $\mu=E_1$. Write
$\sigma=\sin 2k$ and take nonzero physical pairing
$\epsilon$ and scaled temperature $\tau\ge0$ satisfying
$$
   \liminf \sigma^2\log(1/|\epsilon|)>q_*,
          \qquad \liminf\sigma^2\log(1/\tau)>2q_* ,
$$
using infinity at zero temperature. The physical
temperature is $\epsilon^2\tau/2$. With the
[angle-dependent subtraction](SLIDING.md#physical-source-subtraction)
and the thermodynamic limit first,
$$
 \boxed{\displaystyle
      \sigma^2\log(1/P_{\rm spin})\to 3q_*,
       \qquad \sigma^2\log(1/\rho_{\rm spin})\to q_* .}          \tag{BM}
$$
Here $\rho_{\rm spin}$ is the expectation per site
of the actual physical occupation, with no sector
constraint. Both quantities are positive for all
sufficiently small tilts in this regime. The
microscopic coefficient hierarchy in this result
is exponential. It is not a fixed-pairing asymptotic.

## Upper bounds and the negative secant

Choose fixed numbers
$$
         0<q_-<q_*<q_+<T
$$
such that $|\epsilon|\le e^{-T/\sigma^2}$ and
$\tau\le e^{-2T/\sigma^2}$ eventually. Write $P(z)$
for the subtracted physical pressure with $\mu=E_1+z$
at the same temperature, and set
$$
 \lambda=e^{-q_-/\sigma^2},\qquad B=\log(1/\lambda),
        \qquad a=\lambda^2/B,\qquad \nu=e^{-q_+/\sigma^2}.
$$
The [subcritical angular law (BJ)](ANGULAR_LAW.md)
gives $P(0),P(a)=O(\lambda^3/B)$. We need a stronger
upper estimate on $P(-a)$. Choose a fixed small
$\eta>0$ with $(1-\eta)^2 q_*>q_-$. By the proof
of [(BK)](ANGULAR_LAW.md#uniform-energy-control)
at $\beta=0$ the form $G-\eta\mathcal M_c$ is
bounded below by $-o(a) N$ in the bulk. Here
$G=\mathcal M_c+\sigma\mathcal I$. This uses an
intermediate rate strictly between $q_-$ and
$(1-\eta)^2q_*$.

In the physical reduction at $z=-a$ use (27) with
that $\eta$. The coefficient cost $O_\eta(\epsilon^2)$
per particle is $o(a)$. After subtracting the vacuum
background the retained operator is thus bounded
below by $a N/2-C_\eta\epsilon^4 L$ up to end errors.
The pressure of $aN/2$ is bounded by the unrestricted
independent-site expression. The thermal penalty and
norm remainder in the [spin comparison](HOLE_SPIN.md#reduction-at-positive-temperature)
therefore give
$$
 P(-a)\le C_\eta\epsilon^4+
       \tau\log(1+e^{-a/(2\tau)})+
           O(\tau e^{-c/(\epsilon^2\tau)})
                       =o(\sigma^2\nu^3).
$$
At $\tau=0$ omit both thermal errors. This is why
a pressure estimate just at the larger scale $\lambda$
does not suffice for the lower density bound.

## Positive comparison at zero offset

Use the repeated [negative-energy packet (BI)](EXPONENTIAL.md#matching-packets-carrying-a-small-common-momentum)
at density asymptotic to $\nu$. It gives gas pressure
at least $c_1\sigma^2\nu^3$. Its real form per site
is $O(\sigma^2\nu^3)$ by the packet calculation.
Use (27) with a sufficiently small fixed parameter
on this test state. The remaining errors
$O(\epsilon^2\nu+\epsilon^4)$ are $o(\sigma^2\nu^3)$.
Undo the rotations to test the physical pressure,
discarding the nonnegative entropy contribution.
Thus $P(0)\ge c_2\sigma^2\nu^3$.

Together these bounds give the pressure limit as
$q_\pm\to q_*$. For the density, the slope of
$P(z)-\epsilon^2\gamma_\theta(z)$ is the physical
occupation. The subtracted scalar has bounded first
derivative before multiplication by $\epsilon^2$.
The two secants with step $a$ give
$$
 c_3 \sigma^2\nu^3/a-O(\epsilon^2)
                 \le \rho_{\rm spin}
                  \le C\lambda+O(\epsilon^2).
$$
Choose $q_\pm$ close enough to $q_*$ that
$3q_+-2q_-<2T$. The lower error is negligible.
Let $q_-,q_+$ tend to $q_*$ to obtain (BM) for all
limiting densities. This proves the rates without
assuming that the effective particle sectors persist
in the physical chain.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
