# Removing the parity assumption at many crossings

**[Proved.]** Take [the free hypotheses and perturbation
scales](README.md) but allow $V$ in (1) to be an
**arbitrary** finite-range Hermitian spin interaction
summed over translations. Split it under product parity
as $V_{\rm ev}+V_{\rm odd}$. Use only $V_{\rm ev}$ to
define $a,Q,Y$. No symmetry is required of the physical
perturbation or the state.

If $d_*>16$ all the [energy and scaling conclusions](LIMITS.md)
hold unchanged. In particular, for every fixed even $n\ge10$
the [five-state leading spin chain](../d5_recorded_20261219/ALL_EVEN.md)
with $2n$ transverse zeros has
$$
       S(\ell)=(n/6+o(1))\log\ell,\qquad
       \ell(\sqrt\varepsilon+|t|+1/J)\to0
$$
in translation-invariant states of the perturbed **spin**
chain as $\ell\to\infty$, at excess energy density
$\varepsilon$. Here $t$ denotes the new perturbation
strength in spin units. The controls of the original
family are fixed. No momentum independence or common
speed is needed. In particular its original resonant
symbol also qualifies when its crossings are transverse.

For $d_*\le16$ choose any $0<\alpha<d_*/16$ and put
$\lambda=|t|^{1/(2-\alpha)}$. The same conclusions hold
with $|t|$ replaced by $\lambda$ in the **errors and
scale restrictions**. Keep the actual $t$ in $Y$.
In particular the ground energy density is
$e_Y+O(\lambda^2)$, the thermal window is
$\lambda\ll T\ll1$, the finite-size comparison requires
$J\lambda\to0$, and the excitation density in (4) there
is $O(\sqrt\varepsilon+\lambda+1/J)$.

## Proof

Use $\alpha=1$ for the conclusion at $d_*>16$. Apply
[the odd density estimate](../majorana_odd_weight_20261219/DENSITY.md)
to $Y$ with $b\le C|t|$ and fixed support, choosing a
packet exponent strictly above one when $d_*>16$.
The root mean square bound also bounds the mean
absolute value. Together with [the even estimate](README.md)
it gives, in any state,
$$
 J^{-1}|\langle K-Y\rangle|
        \le C t^2+C |t|(\sqrt{\mathcal E}+|t|+1/J)^\alpha .
$$
All energies per cell are bounded in the spin chain.
For any $0<\theta\le1/2$ apply Young's inequality
$|t| x^\alpha\le \theta x^2+C_\theta\lambda^2$
to $\sqrt{\mathcal E}$ and $1/J$. The remaining
$|t|^{1+\alpha}$ is at most $\lambda^2$ since
$(1+\alpha)(2-\alpha)\ge2$. This proves
[(3)](LIMITS.md#comparing-energies) with
$B_\theta=C_\theta J\lambda^2+C\theta/J$.
At $\alpha=1$ one can take $C_\theta=C/\theta$.

All subsequent comparisons use only these form bounds,
the old quasiparticle estimate in terms of $\mathcal E$,
and the quadratic comparison with symbol displacement
$O(|t|)\le O(\lambda)$. For the level statement use
fixed $\theta$ and then take $\theta\to0$, or take it
to zero so slowly that $C_\theta(J\lambda)^2\to0$.
The entropy argument first controls the occupation in
the original state, and then dephases parity. Dephasing
leaves this occupation unchanged and has bounded entropy
cost on an interval. It need not preserve the perturbed
energy.

The result concerns finite-range perturbations of the
spin references. Applying it to a microscopic comparison
requires an actual local perturbation in that reference
space. An extensive operator-norm error by itself is
insufficient. No interacting CFT at fixed $t$ follows.

Codex GPT-6, 2026-12-19. Analytic proof. No independent
review or numerical inputs.
