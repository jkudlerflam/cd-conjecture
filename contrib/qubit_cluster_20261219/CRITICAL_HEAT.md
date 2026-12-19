# Temperature on the scale of the vacuum shift

**[Proved.]** Use the [critical crossover](DROPLET.md)
with $B=\log(1/\lambda)$, $u=u_c+\beta\lambda/B$,
$z=w\lambda^2/B$. Also take temperature $\tau=t\lambda^2/B$,
with $\beta,w,t$ bounded and converging, $t\ge0$. Then
$$
   \frac{B}{\lambda^3}\Pi_u(z,\tau)\ \longrightarrow\
           p_\beta(w)=\sup_{p\ge0}(wp-C_3p^3-2b\beta p^2).
                                                                    \tag{P}
$$
The entropy per site is $o(\lambda)$, including any ground
mixture at zero temperature. Density divided by $\lambda$
has the [same limits or slope interval](DROPLET.md#matching-the-bulk-bounds)
as at zero temperature. These statements hold also for
the unrestricted physical qubit with the pressure subtraction
of [the particle edge](VACUUM_EDGE.md#physical-pressure-and-observables)
and physical temperature $\epsilon^2\tau/2$, for
$0<|\epsilon|=o(\lambda/\sqrt B)$. Take the thermodynamic
limit first throughout. The conclusion concerns temperatures
up to this scale and gives no leading formula for the
smaller entropic contribution.

## Compactness in the critical window

We give estimates also for near-maximizers. Work on long
rings in the staggered gauge. For a translation-invariant
number-diagonal state write
$$
  \rho=\langle N\rangle/L,\quad m=\langle\mathcal M\rangle/L,
  \qquad d=\langle\mathcal D\rangle/L,\quad s=S_{\rm total}/L .
$$
Allow any states with grand pressure functional at least
$-O(\lambda^3/B)$,
$$
       m+\frac{\beta\lambda}B d
                    \le z\rho+\tau s+O(\lambda^3/B).
$$
Uniformly on such sequences,
$$
        \rho=O(\lambda),\qquad m=O(\lambda^3/B),
        \qquad d=O(\lambda^2),\qquad s=o(\lambda).              \tag{Q}
$$
In this argument finite-size errors are taken to zero
first, or along rings chosen sufficiently long at each
$\lambda$. In particular one can take $L^{-1}$ smaller
than any prescribed power of $\lambda$.

By [three-particle exclusion](EXCLUSION.md) and its
detuning estimate,
$$
 m\ge c\rho^3/\log(e/\rho),\quad
 d\le C(\lambda\rho+B m/\lambda),\qquad
 m+\beta\lambda d/B\ge m/2-C\lambda^2\rho/B .
$$
These inequalities can have vanishing end errors. Cut
the ring before applying (15) with $T$ of order $1/\lambda$,
and use the smaller optimized $T$ for the last bound
at negative detuning. The cost of replacing the two
forms by the line forms is $O(1/L)$ before any factors
depending on $\lambda$. For the density bound use
sectors of density at least $\rho/2$ as in (30).

Use the [dyadic entropy argument](ENTROPY.md#an-entropy-estimate-independent-of-lattice-spacing)
at box length $\lfloor1/\lambda\rfloor$. Its estimates
(B),(C) hold without a sign condition on the detuning.
For any fixed small $\eta>0$,
$$
       s\le C_\eta\lambda+C\eta(d/\lambda+m/\lambda^2)
           \le C'_\eta\lambda+C'\eta(\rho+B m/\lambda^2).
$$
Choose $\eta$ small compared with $1/(1+t)$ and absorb
the last term in the energy estimate. Thus
$m\le C(\lambda^2\rho+\lambda^3)/B$. For $\rho\ge\lambda$
the cubic bound now gives $\rho\le C\lambda$. This
proves the first three bounds and $s=O(\lambda)$.

## Local states and entropy

Fix $R>0$ and use $J=\lfloor R/\lambda\rfloor$ sites.
The first three bounds give exactly the [cost bound
for local compactness](ENTROPY.md#passing-entropy-to-the-limit),
since $J^2 d+J^3 m=O_R(1)$. Hence along subsequences
the box states converge in trace norm on the ordered
continuum chambers, with entropy and expected count
converging too. The [interior gradient argument](BOSE.md#interior-kinetic-energy)
uses just (7),(8) and the bounds on $m,d$. Since
$Jm/\lambda^2=O_R(1/B)\to0$, the limiting square root
has zero gradient throughout each open chamber. Each
is connected. The normalized constant
$$
             v_{p,R}=\sqrt{p!/R^p}
$$
is therefore the only occupied spatial mode in count
$p$. The limiting density matrix is a mixture of the
rank-one projections onto these vectors. In particular
its entropy is just the Shannon entropy of the count.

For mean count at most $C R$ this entropy is bounded by
$1+\log(1+C R)$ by comparison with a geometric law.
Subadditivity over translated boxes gives
$$
          \limsup s/\lambda
                      \le (1+\log(1+C R))/R .
$$
Send $R$ to infinity, proving (Q). The order of limits
matters here. No uniform approximation by a constant
state on arbitrarily large macroscopic boxes is assumed.

## Comparing pressures

A translation-invariant number-diagonal Gibbs or ground
state is available on the ring by averaging. It satisfies
the near-maximizer bound by the vacuum comparison. By (Q)
the pressure exceeds its zero-temperature value by
$o(\lambda^3/B)$ at most. This proves (P) for the gas.
The [unrestricted thermal reduction](HOLE_SPIN.md#reduction-at-positive-temperature)
adds $O(\epsilon^4+\tau e^{-c/(\epsilon^2\tau)})$ to
scaled pressure error, with zero thermal error at
$\tau=0$. Apply the [critical form comparison](DROPLET.md#physical-qubits)
by min-max also to traces. It changes $t$ by a factor
tending to one and $w$ by $o(1)$. Both errors are
allowed in (P). Density follows by the same secants
as at zero temperature. For entropy, the forward
temperature secant to any larger fixed scaled $t$
is $o(\lambda)$ by (P). This bounds every maximizing
entropy from above even at zero. The microscopic
temperature conversion cancels the pressure prefactor
in this derivative.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
