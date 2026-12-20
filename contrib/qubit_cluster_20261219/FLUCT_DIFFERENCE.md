# Actual ground-state entropy differences down to zero tilt

**[Proved in ordered limits.]** Use the physical assumptions
of [the occupied qubit fluctuation theorem](FLUCT_FIELD.md),
thermodynamic limit first. Let $Z=\sqrt{\log(1/\lambda)}$,
$|k|=O(\lambda)$, and take strict occupation with positive
limiting $p,A,h$ and scaled temperature tending to zero.
This includes **$k=0$ at exactly zero temperature**.
For each scaled length $l>0$ let $S_\lambda(l)$ now denote
the von Neumann entropy of $\lfloor lZ/\lambda\rfloor$
consecutive physical sites in the actual translation-invariant
equilibrium state. For any fixed $l_0>0$,
$$
 \boxed{\displaystyle
 \lim_{l\to\infty}\lim_{\lambda\downarrow0}
        \frac{S_\lambda(l)-S_\lambda(l_0)}{\log l}=\frac13 .}     \tag{LP4}
$$
In particular the subtraction is another ordinary entropy
in the same state. There is no number projection or angle
measurement in the observable.

More precisely let $V_l,\sigma_l$ be the [count variance
and conditional state](FLUCT_STATE.md) at the limiting
parameters and put
$$
           D(l)=\tfrac12\log V_l+\mathcal S(\sigma_l).
$$
For **any two fixed positive lengths** the inner entropy
difference tends to $D(l)-D(l_0)$. This also holds near
attractive coexistence with an additional multiplier equal
to the limiting occupied probability $a_*$ when it exists.
In that case the right side of (LP4) is $a_*/3$. The result
covers any sequence of invariant equilibrium states under
these hypotheses.

## Proof

By translation invariance use nested intervals. A single
fixed smooth mode of positive integral can be placed inside
both at every sufficiently small mesh. In the same moving
gauge the actual phase law from that mode is the same
for both. By [(LP1)](FLUCT_PHASE_COST.md) their entropy
gains on averaging over number phase differ by $o(1)$,
including when the gain itself has no limit. The gauge
is a tensor product of single-site unitaries, so the
physical entropies are unchanged. Subtract [(FE1)](FLUCT_ENTROPY.md)
for the two averaged intervals. The common offset
$\tfrac12 a\log(2\pi e_{\rm nat} Z)$ and mixing entropy
cancel with the **same actual** density weight $a$ before
taking limits. The two massive vacuum entropies vanish.
Continuity of the limiting states and entropies at fixed
length gives the inner difference asserted above.
Finally [the long-interval calculation](FLUCT_LONG.md#computing-the-coefficient)
has $D(l)/\log l\to1/3$.

This extends the entropy **difference** to tilt zero.
It leaves the absolute occupied phase distribution at
zero tilt open. The first limit changes the microscopic
Hamiltonian. The result neither counts the modes at the
fixed-coupling candidate filling nor proves a microscopic CFT.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
