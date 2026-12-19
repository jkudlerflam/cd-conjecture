# Physical bounds for odd payload insertions

**[Proved, simultaneous limit.]** Work with the variant
and precision of [the state comparison](STATES.md) on
compatible physical rings. Assume simple transverse
nonendpoint crossings, fix $K>0$ and let $F$ project onto
the full physical spectrum through $K/J$ above its ground
in spin units. Take $\mu=C J\xi/t^4=o(1/J)$.

Use a norm-one spin operator on a fixed number of consecutive
payloads, odd under product parity. At a specified physical
location test for the [perfect detector](DETECTOR.md#a-detector-for-the-five-letter-chain)
on these successive cells and apply the operator on their
free bits if all tests pass, giving zero otherwise.
Call this physical observable $O$. The tests leave all
the acted-on bits free. Both $O$ and its adjoint preserve
the perfect subspace and on each perfect origin the
compression is the spin observable or zero. Write $\bar O$
for the average of its translates over the physical ring.

For $0<\alpha<n/8$, $\alpha\ne1$,
$$
 \begin{aligned}
   \|F O F\| &\le C_\alpha\big(J^{-\alpha}+
                             \mu(1+J^{1-\alpha})\big),\\
   \|F\bar O F\| &\le C_\alpha\mu(1+J^{1-\alpha})
                  \quad\text{at independent angles}.           \tag{44}
 \end{aligned}
$$
For even $n\ge10$ one can choose $\alpha>1$. Then the
second error is $O(\mu)$, even though the elementary
subspace error in (38) can be of order $\sqrt\mu+J\mu$.
In particular the **sum** of these physical translates
has compression $o(1/J)$ if $J^3\xi/t^4\to0$. These are
first-order matrix elements in spin units. The estimate
uses no parity assumption on the full five-state bond.

## Proof

Use $P,Q,X$ of (36) in the **unrotated** embedding.
The defect-defect contribution is $O(\mu)$ by (37)
and the two mixed blocks vanish by construction. Let
$Z=P F$. For $h_0=2(K+1)/J$, the shift of the physical
ground from zero is at most $\mu$. Thus (37) gives
$$
     \|1_{(h,\infty)}(X) Z\|\le C\mu(1+1/h),\qquad h\ge h_0 .
$$
Write $Z_h=1_{[0,h]}(X) Z$. For $A=POP$ or $P\bar O P$
the [opposite-seam norm estimate](../majorana_odd_weight_20261219/README.md)
gives
$\|1_{[0,h]}(X) A 1_{[0,h]}(X)\|\le C_\alpha h^\alpha$
for $h\ge h_0$, also after averaging by the triangle
inequality. Consequently the difference of
$Z_{2h}^\dagger A Z_{2h}$ and $Z_h^\dagger A Z_h$
is bounded by $C_\alpha\mu h^{\alpha-1}$ for $h\le1$,
by changing the two factors one at a time. Sum over
dyadic doublings starting at $h_0$ and stop at a cutoff
between one and two. The remaining tail costs $O(\mu)$
directly. This proves the error term in both estimates.

The initial contribution at $h_0$ costs $O(J^{-\alpha})$.
For the average, on every perfect origin the action
commutes with translation through a whole tape, and is
odd. Thus this initial term is exactly zero by the
[free momentum selection rule](../majorana_odd_weight_20261219/MOMENTUM.md)
at independent angles. This proves (44).

The perfect measurement is part of the operator definition.
A general physical field that creates defects can also
have a mixed contribution of order $\sqrt\mu$ by (37).

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
