# Physical qubit pressure through the angular quartet scale

**[Proved, unrestricted, thermodynamic limit first.]** Keep
the [angular critical law](ANGULAR_LAW.md) and its full
open range $q<q_*$, now with a shifted chemical potential
and larger pairing. In detail take $\lambda\downarrow0$,
$B=\log(1/\lambda)$, $k\to0$ and
$$
 \begin{aligned}
 \sin^2(2k)B&\to q\in[0,q_*),\qquad
 H=h_c+\beta\lambda/B,\qquad e^2=\lambda^3/B,\\
 0<\epsilon^2/e&\to r\in[0,\infty),\qquad
 \tau=t\lambda^2/B,\\
 \mu&=E_1+\epsilon^2 s(k,H,0)+w\lambda^2/B .
 \end{aligned}
$$
Use the [moving bond](RESONANT_ANGLE.md), [atom row (28)](MOVING_ATOM.md)
and scaled pressure
$P_{\rm spin}=-2 f_{\rm spin}/\epsilon^2-2+\epsilon^2\gamma_\theta$
with the [vacuum term](SLIDING.md#physical-source-subtraction)
at the actual parameters, and microscopic temperature
$\epsilon^2\tau/2$. Use fixed or converging $\beta,w,t$
with $t\ge0$. Then
$$
 \boxed{\displaystyle
 \frac{P_{\rm spin}}{e^2}\longrightarrow
 \sup_{p\ge0}\{wp-C_3(1-q/q_*)p^3-2b\beta p^2\}
         +r^2\{\chi_0(F_0)-c_0\}.}                              \tag{29}
$$
The additive coefficient is
[$80.1681695807304\pm1.5\,10^{-11}$](QUARTET_BOUND.md).
In particular the susceptibility uses the zero-momentum
critical quartet even when $|k|/\lambda$ diverges.
The scaled density lies asymptotically in the convex
hull of the maximizers. Entropy per physical site is
$o(\lambda)$. Both conclusions allow bounded ratios
$\epsilon^2/e$ by subsequences.

For an example with no atom recentering let
$H=h_c$, $\mu=E_1+\epsilon^2 v$, $\tau=O(\epsilon^2)$,
$\sin^2(2k)\log(1/|\epsilon|)\to q<q_*$. Then
$$
 \frac{\rho_{\rm spin}}{|\epsilon|\sqrt{\log(1/|\epsilon|)}}
 \longrightarrow
 \sqrt{\frac{(v-\sigma(u_c,0))_+}{3 C_3(1-q/q_*)}} .
$$
Indeed choose $\lambda^2/B=\epsilon^2$ so $r=0$,
$B/\log(1/|\epsilon|)\to1$, and use continuity of (28).
At $v=0$ the prefactor grows by $(1-q/q_*)^{-1/2}$
relative to [the symmetric result](ATOM_PRESSURE.md).
These hypotheses exclude the endpoint $q=q_*$.

## Quartet fields with vanishing microscopic momentum

Let $\zeta=w\lambda^2/B$ and set
$$
 K_0=\mathcal M_c+\sin(2k)\mathcal I+
                         \beta\lambda\mathcal D/B-\zeta N .
$$
Consider first the gas $K_0+eA_{U;k}$ of (26), for
$U$ tending to a profile $U_0$ in an exponentially
weighted summable norm. Its pressure divided by $e^2$
tends to the same supremum as in (29) plus
$\chi_0(U_0)$. Moreover in every near optimizer up
to $o(e^2)$ per site, (12) with multiplier
$\exp(4ikx)$ in the annihilator average tends to
$-G_0^{-1}U_0$. Here $G_0$ denotes the critical quartet
fibre.

To prove this, the perturbation costs $O(e\sqrt m)$
per site by triple control, so by (BK) one can
reserve a fixed positive share of the real form and
pay $O(e^2)$. The compactness proof of
[the angular law](ANGULAR_LAW.md#uniform-energy-control)
applies unchanged, using number averaging in the
entropy upper bound. Thus
$$
         m=O(e^2),\qquad \rho=O(\lambda),\qquad d=O(\lambda^2).
                                                                    \tag{30}
$$
Use rings with the phase rounded to the mesh,
taking length to infinity first, or cut a seam.
The states can be averaged over translation combined
with a number rotation.

Repeat [the trace proof](FOUR_TRACE.md) with the
uniform profiles (W). The multiplier on each translated
test has modulus one. In a step moving the leftmost
particle the shifted multiplier has an extra phase
$e^{\pm4ik}$, tending to one. For each fixed collection
of steps this error vanishes by the polynomial
pattern bound after normalization, before exhausting
the octant. Likewise the profiles on fixed gaps tend
to their critical values. The anchor estimate (14)
is uniform. Hence all pointwise limits belong to
$\mathcal H_0$, with correct pairings against
exponentially decaying profiles. There is no need
to approximate the multiplier uniformly in $x$.

For [stationarity (16)](FOUR_PRESSURE.md#recovering-the-response-from-stationarity)
use the raising test with phase $e^{-4ikx}$ minus its
adjoint. Its commutator with the source has the same
vacuum diagonal because the two phases cancel. Its
commutator with $K_0$ has a vacuum column given by
the four-body fibre at phase $e^{-4ikx}$ acting on
the relative test. On every finite test this converges
to $G_0$ applied to that test, by the bounded hop
lengths and convergence of all coefficients. The
other entries cost $O(\sqrt{\rho m})=o(e)$ by the
occupied-input argument of (16). Thus the same
stationarity, energy-space uniqueness and convex
secants give the asserted response and pressure,
including stability for near optimizers.

## Physical chain

Use (26) with $z=\mu-E_1$. Replacing $s(k,H,z)$ by
$s(k,H,0)$ costs $O(\epsilon^2|z|\rho)$, and
$|z|=O(e)$. The remainder (27) is $o(e^2)$ on (30).
Conversely before using (30), by weighted squares
the remainder, the quartet, and the row replacement
together cost at most
$$
       \eta m+C_\eta(\epsilon^2 d+e^2)
$$
for any fixed small $\eta>0$. By the uniform (15)
with length of order $1/\lambda$,
$d\le C(\lambda\rho+Bm/\lambda)$ and
$\epsilon^2=o(\lambda/B)$. Thus (BK) again leaves a
fixed share of $m$ with at most $O(\lambda^2/B)$
extra cost per particle and $O(e^2)$ per site. The
same compactness gives (30) on both optimizing sequences.

Test either optimizer in the other functional,
keeping the actual local scalar, and use the
[penalty comparison](FOUR_SPIN.md#reduction-with-an-error-smaller-than-the-pressure)
including its exponentially small thermal allowance.
The gas assertion with $U=(\epsilon^2/e)F$ proves (29).
The physical density secants have only $O(\epsilon^2)$
extra slope from the smooth vacuum subtraction, which
is $o(\lambda)$. The temperature secants give
$o(\lambda)$ entropy since the limit is independent
of $t$, including by the right secant at zero.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
