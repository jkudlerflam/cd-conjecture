# Tilt-dependent critical pressure and physical interval states

**[Proved.]** Use $B=\log(1/\lambda)$, $\lambda\downarrow0$
and the [moving gauge](RESONANT_ANGLE.md). Allow $k\to0$
with
$$
       \sigma^2 B\to q\in[0,q_*),\qquad
       H=h_c+\beta\lambda/B,\qquad
       \mu=E_1+w\lambda^2/B,\qquad \tau=t\lambda^2/B.
$$
The parameters $\beta,w,t$ can converge to any fixed
real values with $t\ge0$. Use the actual
$E_1=-6c-2H$ and [rate $q_*$](EXPONENTIAL.md).
Define
$$
    C(q)=C_3-\frac{4 B_1^2}h q=C_3(1-q/q_*),\qquad
    Q(p)=C(q)p^3+2b\beta p^2 .
$$
The canonical gas energy at zero temperature and the
grand pressure at temperature $\tau$ satisfy
$$
 \begin{aligned}
   B F(\rho)/\lambda^3&\longrightarrow (\operatorname{co}Q)(p)
                                      &&(\rho/\lambda\to p),\\
   B \Pi(\mu,\tau)/\lambda^3&\longrightarrow
                              \sup_{p\ge0}(wp-Q(p)).
 \end{aligned}                                                     \tag{BJ}
$$
All the [density and corner rules](DROPLET.md#matching-the-bulk-bounds)
and [Poisson limits](POISSON.md) for occupation statistics
use the same replacement of $C_3$ by $C(q)$. The entropy
per site is $o(\lambda)$.

The pressure statement, density, occupation statistics
and entropy bound transfer to the unrestricted
**physical qubit** for $0<|\epsilon|=o(\lambda/\sqrt B)$,
using [the angle-dependent subtraction](SLIDING.md#physical-source-subtraction)
and microscopic temperature $\epsilon^2\tau/2$. In
particular if $q>0$, in the moving gauge the whole
physical limiting interval state is number diagonal,
as in [(R)](POISSON.md), and the interval entropy
converges. For $q=0$ use the same assertion if
$\liminf |k|/\lambda>0$ and otherwise retain the
possible angular ambiguity of (T). State statements
use translation-invariant equilibrium states at
convergent scaled mean density and the thermodynamic
limit first. The requirement $q<q_*$ is strict.

## Uniform energy control

There is some $\eta>0$ for which in the bulk
$$
 G:=\mathcal M_c+\sigma\mathcal I+
       \beta\lambda\mathcal D/B
      \ \ge\ \eta\mathcal M_c-C\lambda^2 N/B .                  \tag{BK}
$$
To see this use a coefficient $\gamma<1$ sufficiently
close to one that $\gamma^2 q_*>q$. Apply the
[block argument (BE)](BLOCK_DRIFT.md) with
$\gamma_k=\gamma-C_m|\sigma|$ and choose
$q<q_-<\gamma^2 q_*$. Exactly as for [(BH)](EXPONENTIAL.md)
the negative part of $\gamma\mathcal M_c+\sigma\mathcal I$
costs per particle at most $C\sigma^2 e^{-2q_-/\sigma^2}$
(with zero cost at $\sigma=0$). This is $o(\lambda^2/B)$.
For the signed detuning use [(15)](EXCLUSION.md)
with $T$ a sufficiently small fixed multiple of
$1/\lambda$, using [the extended real profiles](RESONANT_ANGLE.md#uniform-bounds-at-both-ends).
This costs at most half the remaining real coefficient
plus $C\lambda^2 N/B$. The comparison holds up to
bounded end errors before taking the bulk limit,
by the stated summation over blocks.

Consequently [(Q)](CRITICAL_HEAT.md#compactness-in-the-critical-window)
holds with $m$ there interpreted as the mean real
energy $\mathcal M_c/L$. Indeed (BK) replaces the
retained lower form there. All density and displacement
estimates use only triple exclusion and the profiles
(W), with uniform constants. The interior kinetic
comparison uses the isolated edge lower coefficient
tending to $h>0$. Thus on sequences with pressure
functional at least $-O(\lambda^3/B)$, the density
is $O(\lambda)$, the real energy per site is
$O(\lambda^3/B)$, and the entropy per site is
$o(\lambda)$ by the constant-mode argument. As before,
the measured point process in scaled coordinates is
a mixture of Poisson laws with a common random
intensity $X$.

## Lower bound on the energy of that mixture

We show
$$
               \liminf B\langle G\rangle/(L\lambda^3)
                                \ge\mathbb E Q(X).              \tag{BL}
$$
Keep the block parameters $m,K$ fixed large enough
for (BH) with $q<q_-<q_*$ and
$\gamma_k=1-C_m|\sigma|$. In (BE) add
$\beta\lambda D/B$ to the conditional form $L_s$.
Uniformly in $s$, the resulting lower bound after
multiplication by $B/\lambda^2$ is bounded below by
a fixed negative constant. Indeed for $s\ge1/\lambda$
use the first line of (BE), the final $D$ bound there
and $\sigma^2 B=O(1)$. For $s<1/\lambda$, reserve a
small positive part of $M$ by (BH) at $\gamma<1$
still sufficiently close to one. The remaining
$1/(s^2\log(e s))$ term in (BH) absorbs the
$O(\lambda/(Bs))$ term up to $O(\lambda^2/B)$,
and the reserved part absorbs $O(\lambda\sqrt M/B)$.

If $s\lambda\to r\in(0,\infty)$ we need only
$s^2\log s\, M=O(1)$ by the first line of (BE)
and the bound on $D$. Then $sD\to2bK^2$ and
$\sigma^2\log s\to q$. Thus the scaled conditional
lower limit is at least
$$
       \frac{C_3 K(K-1)(K-2)-q b_K^2 V_{K,m}/(4h)}{r^2}
                                  +\frac{2b\beta K^2}{r}.
$$
Apply [the span measure argument](POISSON.md#a-lower-bound-sensitive-to-fluctuations)
with $K$ moving positions. It uses convergence of local
counts with their means, proved above, and the uniform
lower bound just obtained. Conditional on $X>0$ the
normalized span has inverse moments $X/K$ and
$X^2/(K(K-1))$, and the intensity of starting particles
is $X$. Divide by $K$ on summation. The first
coefficient is positive for the large block parameters
chosen above, giving finite third moment on sequences
of bounded scaled energy. Send $m\to\infty,\ K/m\to\infty$
using (BC) and $b_K\to1$. This proves (BL).

## Matching and transfer

For positive limiting scaled density use the
[drifting packet](EXPONENTIAL.md#matching-packets-carrying-a-small-common-momentum)
with $\nu=\rho\sim p\lambda$ and momentum
$-2B_1\sigma\nu/h$. The real cost per particle is
at most $(C_3+o(1))\nu^2/\log(1/\nu)$ before shifting.
The extra energy from shifting and the odd form is
$-(4B_1^2/h+o(1))\sigma^2\nu^2$ and the nearest
gradient per particle remains $(2b+o(1))\nu$.
Since $\log(1/\nu)\sim B$ this gives $Q(p)$ after
the scaling and packet repetition. It also works
when $q=0$. Mix densities to obtain the convex
envelope, including zero. Canonical minimizing states
now satisfy the energy bounds used above by this trial
comparison and averaging over translations. Jensen's
inequality in (BL) and direct maximization of the
grand functional prove (BJ). Equality forces the same
support alternatives for $X$ as in (R), using $C(q)$.

For the physical chain, the pair inverse in the
[angular source proof](SLIDING.md#physical-source-subtraction)
is still uniformly localized since $\mu<-6$ at small
$\lambda$. In (27) and the [state comparison](SPIN_COUNTS.md#mapping-the-actual-state-into-the-gas)
use $\mathcal M_c$ for the form controlling triple
probabilities. Set the error parameter equal to
$|\epsilon|\sqrt B/\lambda\to0$. Equation (BK)
absorbs that part of the real form. All scaled errors
are then $o(\lambda^3/B)$ by the same estimates.
The opposite comparison uses the optimizing gas
state as a test after undoing the rotations. This
proves the pressure, the same failure bound, and
the transfer of near-maximizers. Convex secants
give the physical density and bulk entropy conclusions.
The occupation comparison and local entropy transfer
use [the same locality bounds](SPIN_COUNTS.md#passing-back-through-the-rotations).
Finally [sliding the interval](SLIDING.md#sliding-the-interval)
uses just $|k|/\lambda$ bounded away from zero,
automatic for $q>0$. This proves number diagonality
of the limiting family in the indicated range.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
