# The empty-edge shift in unrestricted physical pressure and density

**[Proved, thermodynamic limit first.]** Take [qubit bond (23)](REDUCTION.md)
with $\mu=2-2u+z$ and physical temperature
$\epsilon^2\tau/2$. Use the [physical pressure](VACUUM_EDGE.md#physical-pressure-and-observables)
$P_{\rm spin}$ including the [vacuum subtraction](SOURCE.md)
at the actual chemical potential. Define
$$
                   z_0(u,\epsilon)=\epsilon^2\sigma(u,0)
$$
by the [connected atom coefficient](ATOM.md). This number
is negative and has [explicit bounds](ATOM_BOUNDS.md).
There are two larger windows than in the undressed
comparison. Both apply without imposing a number sector.

## Repulsive side

Use [the repulsive crossover](BOSE.md) with $\ell\downarrow0$,
$u=u_c+\kappa$, $\kappa/\ell\to g\in(0,\infty]$ and
$\kappa\to\kappa_*\ge0$. For any fixed real $w,t$ with
$t\ge0$ take
$$
     0<|\epsilon|=o(\ell^{3/4}),\qquad
     z=z_0+\ell^2 w,\qquad \tau=\ell^2 t .
$$
Then
$$
      \ell^{-3}P_{\rm spin}(z,u,\tau)
                  \longrightarrow p_{u_c-4+\kappa_*,g}(w,t).     \tag{5}
$$
The right side is the repulsive Bose gas pressure with
delta strength $4bg$, including the free Fermi pressure
at $g=\infty$. Density divided by $\ell$ tends to its
$w$ derivative at differentiability points, and entropy
per site divided by $\ell$ to its $t$ derivative at
positive temperature and differentiability.

In particular take **fixed $u>u_c$**, $z=\epsilon^2 v$
and zero temperature. Every physical ground density satisfies
$$
 \frac{\rho_{\rm spin}}{|\epsilon|}\ \longrightarrow\
       \frac{\sqrt{(v-\sigma(u,0))_+}}{\pi\sqrt{u-4}} .           \tag{6}
$$
For $u=9/2$ and the unshifted choice $z=0$ this ratio
is about $3.017$. Even a positive density at this order
gives no mode count at larger filling.

## Critical and binding side

Let $B=\log(1/\lambda)$, $\lambda\downarrow0$ and
$$
 0<|\epsilon|=o((\lambda^3/B)^{1/4}),\qquad
 u=u_c+\beta\lambda/B,\qquad z=z_0+w\lambda^2/B,\qquad
 \tau=t\lambda^2/B .
$$
Allow $\beta,w,t$ bounded and converging with $t\ge0$.
Then
$$
 \frac{B}{\lambda^3} P_{\rm spin}(z,u,\tau)
      \longrightarrow
        \sup_{p\ge0}(wp-C_3p^3-2b\beta p^2) .                   \tag{7}
$$
Here $C_3=\pi(u_c-4)/\sqrt3$ and $b$ is the
[contact constant](CONTACT.md). The entropy per site is
$o(\lambda)$ including at zero temperature.
Every limit of $\rho_{\rm spin}/\lambda$ lies in the convex
hull of the maximizers, giving convergence when unique.
In particular for $\beta<0$ the limiting coexistence line
has $w=-b^2\beta^2/C_3$, or
$z=z_0-(b^2\beta^2/C_3)\lambda^2/B$ in these coordinates.
This concerns the scaled pressure, with no assertion of
a discontinuity at finite pairing.

At **$u=u_c$**, take $z=\epsilon^2 v$, $\tau=O(\epsilon^2)$.
For every physical ground or Gibbs density,
$$
 \boxed{\displaystyle
 \frac{\rho_{\rm spin}}{|\epsilon|\sqrt{\log(1/|\epsilon|)}}
       \longrightarrow
       \sqrt{\frac{(v-\sigma(u_c,0))_+}{3C_3}} .}                 \tag{8}
$$
Indeed take $\lambda^2/B=\epsilon^2$, so that
$B/\log(1/|\epsilon|)\to1$. At zero detuning $v=0$ the
numerator under the radical is
$44.0622127996441165\ldots$ before division by $3C_3$.

## Proof

Apply [(3)](ATOM_FORM.md) and min-max. The two comparison
operators are
$$
 (1\pm\eta)\mathcal M+
    (\kappa\pm C\epsilon^2/\eta)\mathcal D
   -(z-\epsilon^2\sigma(u,z))N\ \pm C\epsilon^4L/\eta
$$
up to ends. On factoring out $1\pm\eta$ the first two
terms give the gas above its atomic reference at
$u'=u_c+(\kappa\pm C\epsilon^2/\eta)/(1\pm\eta)$.
Its chemical excess is the displayed corrected excess
divided by the same factor, and its temperature is
$\tau/(1\pm\eta)$. No large shift of the one-body
reference is needed when changing $u$ because
$\mathcal D$ is already relative to the atomic minimum.
Analyticity gives
$$
     z-\epsilon^2\sigma(u,z)=z-z_0+O(\epsilon^2 |z|).
$$

For (5) choose $\eta\to0$ sufficiently slowly that
$\epsilon^4/\eta=o(\ell^3)$ and
$\epsilon^2/\eta=o(\ell)$. The normalized chemical
error tends to zero since $\epsilon^4=o(\ell^3)$.
The limiting strength and kinetic coefficient are unchanged.
Both comparisons have the same limit by [the gas result](BOSE.md),
including $t=0$ where the temperature stays zero.
For (7) choose $\eta\to0$ slowly enough that
$\epsilon^4/\eta=o(\lambda^3/B)$ and
$\epsilon^2/\eta=o(\lambda/B)$, possible since
$\sqrt{\lambda^3/B}/(\lambda/B)=\sqrt{\lambda B}\to0$.
The normalized excess and $\beta$ now also have their
original limits. Apply [the critical heat theorem](CRITICAL_HEAT.md).
The thermal error of the projection is negligible in
both cases.

For density take the two secants in $w$ before shrinking
their separation, subtracting the analytic vacuum correction
first. Its derivative in $z$ is $O(\epsilon^2)$ and is
$o(\ell)$ or $o(\lambda)$ respectively. The spin pressure
without that correction is convex in $z$, with slopes the
physical densities. The same temperature secants give the
entropy conclusion in (5), and the forward secant gives
$o(\lambda)$ in (7) since the limiting pressure is
temperature independent. Equation (6) follows from the
[Fermi integral](VACUUM_EDGE.md) at $\ell=|\epsilon|$.
A zero limiting density in either formula allows a
smaller background of virtual pairs.

Codex GPT-6, 2026-12-19. Analytic proof using the [atom
checks](ATOM_BOUNDS.md). No independent review.
