# Removing the quartet response from scaled interval states

**[Proved.]** Throughout [the tilted pressure theorem (29)](ANGULAR_SPIN.md)
the **physical** qubit count and interval-state conclusions
[(R)](POISSON.md), [(T)](SPIN_COUNTS.md) hold with
$C_3$ replaced by $C=C_3(1-q/q_*)$. This includes
the symmetric line and all bounded $\epsilon^2/e$.
Use the moving gauge and translation-invariant equilibrium
states, allowing translation averages of ground states.
Take the thermodynamic limit first. Along subsequences
use the limiting scaled physical density $p$.

* Counts on the scale $1/\lambda$ form a homogeneous
  Poisson process of intensity $p$ away from coexistence.
  At $\beta<0$, $w=-b^2\beta^2/C$, the joint law is
  that of a single random intensity for the entire process.
  It equals $p_*=-b\beta/C$ with probability $p/p_*$
  and zero otherwise.
* The interval states in the step embedding have
  subsequential trace-norm limits (T) with the indicated
  intensity law, and the interval entropies converge
  along those subsequences. When $\liminf |k|/\lambda>0$
  they are number diagonal, so the interval entropy
  converges to the Shannon entropy of the count law.
  The proof below by itself leaves the small-angle
  coherent measure open.

The issue is that the rotated equilibrium state need
not optimize the number-conserving gas to leading order.
It can lose a whole susceptibility in scaled pressure
when the quartet perturbation is simply dropped.

## An energy-space rotation

Use $K_0,e$ of (29), or the symmetric repulsive row
of [(15)](FOUR_PRESSURE.md) with $k=0$ and the analogous
number-conserving Hamiltonian. Use $a=0$ in the angular
case. Suppose a state $\Gamma$ optimizes
$K_0+e A_{U;k}$ to $o(e^2)$ per site, including entropy
at the specified temperature, where $U\to U_0$ in the
exponentially weighted norm. Put $v=G_a^{-1}U_0$ and
$\chi=\|v\|_a^2$. Write $P$ for the limiting scaled
number-conserving pressure. For every finitely supported
profile $h$ let $S_{h;k}$ be creation with this profile
and phase $e^{-4ikx}$ minus adjoint, and define
$$
        \Gamma_h=\exp(eS_{h;k})\Gamma\exp(-eS_{h;k}).
$$
If $W_0$ is the number-conserving pressure functional
per site then
$$
               e^{-2} W_0(\Gamma_h)
                   \longrightarrow P-\|h-v\|_a^2 .              \tag{31}
$$
Here $e^{-2}$ means division by the scale $e^2$.

Indeed by the annihilator response in (15) or (29)
the mean of $A_{U;k}/(Le)$ tends to $-2\chi$, so
$W_0(\Gamma)/e^2\to P-\chi$. The unitary preserves
entropy. Its change to the energy per site divided
by $e^2$ is
$$
 \frac{\langle[K_0,S_{h;k}]\rangle}{Le}+
 \frac{\langle[[K_0,S_{h;k}],S_{h;k}]\rangle}{2L}+O_h(e).
$$
The first term tends to $-2\operatorname{Re}\langle h,U_0\rangle$
by the same vacuum column and occupied-input bounds
as in the stationarity proof. The second tends to
$\langle h,G_a h\rangle$, since only the vacuum
diagonal survives in the dilute limit. The remainder
uses a fixed number of finite-range commutators.
This proves (31). In particular the energy deficit
can be made arbitrarily small by a finite profile,
even when the inverse only exists in the completion.

## Return to the actual qubits

Use the [failed-bond erasure](SPIN_COUNTS.md#mapping-the-actual-state-into-the-gas)
after the six penalty rotations and before the two
source rotations of (26). Keep the resulting gas
mixture $\Gamma$ **without** number averaging. If
$f$ denotes the mean failure count per site, the
pressure comparison retains a loss at least
$c' f/\epsilon^2-\tau H_2(f)$ before the estimates
of (27). The entropy bound holds before number
averaging by the same pinching and mixing argument.
Pay for the binary entropy with half that penalty
up to $o(e^2)$. The compactness estimate (30) and
the matching lower pressure in (29) then imply
$$
 f=o(\epsilon^2 e^2),\qquad
 \Gamma\text{ is within }o(e^2)\text{ per site of the
 gas optimum with }U=(\epsilon^2/e)F .
$$
Here $F$ is the actual column of (26). Take a
subsequence with converging $\epsilon^2/e$.

Choose finite profiles converging to $v$ in (31),
and pass through them sufficiently slowly as
$\lambda\downarrow0$. This gives a number-conserving
gas near optimizer in the sense of the pressure
functional, without imposing any phase symmetry
on its state. Number averaging now preserves the
energy and only improves the entropy, so the
[angular gas theorem](ANGULAR_LAW.md#lower-bound-on-the-energy-of-that-mixture)
applies to the averaged state. In particular its
constant-mode mixtures obey (R) with the stated
replacement of $C_3$. As in [the count proof](SPIN_COUNTS.md#passing-back-through-the-rotations)
the local compactness and entropy bounds also hold
before the average. The rotation with profile $h$
respects the combined translation and phase covariance.

For clarity, the slow diagonal choice preserves all
the required local comparisons. For fixed $h$, on
$J=\lfloor R/\lambda\rfloor$ sites the extra rotation
moves the marginal by trace distance $O_h(e(J+1))=o(1)$
by discarding the exterior evolution in the separated
unitary approximation. Internal unitaries preserve
entropy and the crossing terms cost $O_h(e)$ in
trace distance, giving vanishing entropy error even
by continuity on all $J$ sites. The change of total
density is at most $O_h(e)=o(\lambda)$ by the
commutator with $N$. Take the diagonal slowly enough
to retain these estimates for every fixed $R$ and
to retain (31) to vanishing error. One can impose
them for all $J\le l/\lambda$ at stage $l$ after
fixing that stage's profile.

The earlier rotations and erasure satisfy the same
[long-interval comparison](ATOM_STATES.md#rotations-on-intervals-longer-than-the-inverse-pairing).
In that proof $J\epsilon^2=o(1)$ and
$J\sqrt{(J+1)f}=o(1)$ still hold at the bounded
ratio. The two source generators have uniform
exponential moments, and their charges are still
two up to sign. Thus the scaled mean density and
all interval conclusions before averaging transfer
to the physical chain. Apply the [coherent representation](SPIN_COUNTS.md#coherent-state-representation)
and [sliding](SLIDING.md#sliding-the-interval) exactly
as there. This proves the assertions.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.

[Independent thermal twists](THERMAL_PHASE.md) now fix the entire
limiting state at positive scaled temperature, even for $k=0$.
