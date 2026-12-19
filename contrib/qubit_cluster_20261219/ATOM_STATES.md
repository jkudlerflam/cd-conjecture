# Physical interval states through the shifted crossover

**[Proved.]** The [coherent interval representation (T)](SPIN_COUNTS.md)
and the Poisson and coexistence laws there extend to the
entire [shifted critical window (7)](ATOM_PRESSURE.md#critical-and-binding-side).
They concern measurements on actual qubits with no erased
sites in the observable. In particular at $u=u_c$,
$\mu=2-2u_c$, physical temperature $O(\epsilon^4)$, choose
$\lambda^2/\log(1/\lambda)=\epsilon^2$. The limit of counts
on intervals of length $R/\lambda$ is a homogeneous Poisson
law of intensity
$$
         \sqrt{-\sigma(u_c,0)/(3C_3)}=4.25415944\ldots
$$
per scaled length. Disjoint interval counts are independent.

One can also use the [small angular detuning](SLIDING.md)
with $|\theta|=o(\sqrt{\lambda/B})$, $B=\log(1/\lambda)$.
Use its minimum $E(k)$, vacuum subtraction $\gamma_\theta$
and interval gauge, now with
$$
  u=u_c+\beta\lambda/B,\quad
  \mu=E(k)+\epsilon^2\sigma(u,0)+w\lambda^2/B,\quad
  \tau=t\lambda^2/B,\quad
  0<|\epsilon|=o((\lambda^3/B)^{1/4}).
$$
The shifted pressure (7), density and entropy conclusions
still hold. In translation-invariant equilibrium states,
including translation averages at zero temperature, along
a subsequence with a limiting scaled density, the physical
interval states have precisely the conclusions (T) with
the intensity distribution of [(R)](POISSON.md).
At $\liminf|\theta|/\lambda>0$ every such limit is number
diagonal. Entropies of fixed scaled intervals converge
to those of the limiting states along convergent
subsequences, in particular to the count entropy under
that additional angular hypothesis. The angle law at
zero tilt remains unspecified.

## Pressure estimates with tilt

Use the exact pair rotation of
[the tilted source](SLIDING.md#physical-source-subtraction).
Add the triple generator of [the atom calculation](ATOM.md),
at the symmetric parameters $u,\mu$, expressed in the
original physical gauge before applying the new on-site
phase. Use the sign of the actual separation-three source
in this conversion. Equivalently at zero angle with gauge
$e^{-i\pi/4}i^j$ the scaled pair source is negative, so
both raising generators of that calculation get the same
minus sign. In physical variables both are translation
invariant. The extra generator has zero vacuum action.

The resulting [form estimate (2)](ATOM_FORM.md) in the
new gauge, **per site**, with $m,d,\rho$ now the intensive
quantities of (Q), needs just the extra allowance
$$
 C\left(\theta^2 d+|\theta|\sqrt{md}
         +|\epsilon\theta|\sqrt{\rho m}
         +\epsilon^2|\theta|\rho\right).                         \tag{9}
$$
Indeed the first two terms are (U) of the tilted proof
after subtracting the true atomic minimum. For the third,
the empty column of the order-one raising term is still
zero. The local one-to-three monomials have coefficients
equal to those of the symmetric calculation times the
common additional phase $e^{-2ik x_1}$ at the first
output particle, plus $O(|\theta|)$ in the exponentially
weighted local norm with a reduced decay exponent.
To see this, factor that phase from the gauge of each
monomial. Every remaining coordinate in the exponent is
a displacement within the support. The pair inverse is
differentiable with exponentially summable derivatives
by its diagonal expansion. Every other coefficient is
a finite commutator of similarly bounded terms, and
$k=O(\theta)$. The common phase leaves the constant-column
subtraction unchanged. Bound the difference by the
one- and three-particle probability estimates in (28).
At order two the neutral row after vacuum subtraction
changes by $O(|\theta|)$ in the same norm, with no common
phase for neutral terms. Its expectation costs at most
$C|\theta|\rho$ before multiplying by $\epsilon^2$.
The change from $\sigma(u,\mu-2+2u)$ to $\sigma(u,0)$
is also bounded by $C(\theta^2+\epsilon^2+\lambda^2/B)$.
The other counts in (2) use only the unchanged local
probability bounds.

Using $d\le C(\lambda\rho+B m/\lambda)$ the added errors
are $o(1)(m+\lambda^2\rho/B)$, since
$\epsilon^2|\theta|=o(\lambda^2/B)$ and
$|\epsilon\theta|=o(\lambda/\sqrt B)$. The chemical
replacement just described costs $o(\lambda^2/B)$
per particle after multiplication by $\epsilon^2$.
The symmetric error (3) is of the same absorbable type
plus $o(\lambda^3/B)$ by the slow choice of $\eta$ in
the proof of (7). The [critical compactness proof](CRITICAL_HEAT.md#compactness-in-the-critical-window)
therefore applies unchanged to near optimizers and
bounds all these errors by $o(\lambda^3/B)$.
The variational comparison in both directions gives
(7) and its secant consequences.

In particular carry out the [state erasure and number
average](SPIN_COUNTS.md#mapping-the-actual-state-into-the-gas),
using the combined source rotation. Cutting a seam or
rounding the momentum to the ring mesh costs vanishing
density in the thermodynamic limit. With $f$ the
intensive probability of failed penalty bonds, the
same entropy payment and near-maximizer comparison
now give
$$
      f=o(\epsilon^2\lambda^3/B),\qquad
      \rho=O(\lambda),\quad d=O(\lambda^2),\quad
      m=O(\lambda^3/B).
$$
The rotated gas after phase averaging is within
$o(\lambda^3/B)$ of the symmetric gas optimum at the
**shifted** value of $w$ in the display above. Thus
(R) applies. Before averaging, local compactness and
entropy convergence hold by the same number-preserving
local cost bound as in the proof of (T).

## Rotations on intervals longer than the inverse pairing

Here $J=\lfloor R/\lambda\rfloor$ and $J|\epsilon|$
need not be small. Two improvements of the interval
comparison are needed.

First, an internal order-one generator has the form
$G=G^+-(G^+)^\dagger$, raising and lowering by two.
For the first penalty generator this follows directly
from the adjacent pair terms, and for the combined
source generator from the two displayed substitutions.
On any interval state $\psi$ of mean count $n_I$,
$$
                \|G\psi\|^2\le C J(1+n_I).
$$
Indeed each local lowering term annihilates the local
vacuum. Cauchy-Schwarz with the exponentially summable
norm weights gives a squared norm for their sum at
most $CJ n_I$ by bounded weighted overlap. The raising
sum has the same bound plus $CJ$, by commuting the two
sums and using that disjoint terms commute. Use local
legality tests for the gas operators on the full spin
space. Purification covers mixed states. Hence the
internal rotation moves the state by trace distance
$O(|\epsilon|\sqrt{J(1+n_I)})$. The density comparison
by the square-root differential inequality in the
[physical count proof](SPIN_COUNTS.md#passing-back-through-the-rotations)
still gives $O(\lambda)$ at every intermediate stage
and a change $o(\lambda)$, since $\epsilon^2=o(\lambda)$.
Apply the internal estimate on the interval marginal
of the actual input of each gate, so $n_I=O_R(1)$.
The higher-power rotations use just $O(J\epsilon^2)$.
The failure erasure changes the interval state by
$O(\sqrt{(J+1)f})$ as in the earlier proof.
These errors vanish.

Second, for entropy retain the internal and exterior
unitaries. Split a generator into their sum $A$ and
the crossing part $C$. Replace its exponential at
strength $\xi$ by $e^{\xi A} e^{\xi C}$. The norm
error is at most $\xi^2\|[A,C]\|/2=O(\epsilon^2)$
by the two-integral identity and unitarity, since only
terms meeting the crossing supports contribute.
Truncate $C$ to distance $O(\log J)$ from the ends,
at norm cost $O(J^{-3})$. Thus the entropy errors
from these replacements and from erasure vanish by
ordinary continuity on $J$ spins, since
$J(\epsilon^2+J^{-3}+\sqrt{(J+1)f})=o(1)$.

The remaining crossing unitary moves the marginal
by trace distance $D=O(|\epsilon|)$ and leaves its
interior outside these collars unchanged. The entropy
difference is therefore a **conditional** entropy
difference for only $q=O(\log J)$ boundary spins.
Its magnitude is at most
$2Dq\log2+(1+D)H_2(D/(1+D))$. Indeed use the two
common-mixture decompositions of the ordinary continuity
proof. Conditional entropy is between $\pm q\log2$,
concave by strong subadditivity and bounded above on a
mixture by the average plus the mixing entropy by
ordinary entropy inequalities. This proves the bound,
which tends to zero. All rotations have now been
transferred with vanishing entropy error.

The [coherent representation](SPIN_COUNTS.md#coherent-state-representation)
and the [sliding argument](SLIDING.md#sliding-the-interval)
use only these local convergences, the same phase
covariance, and the averaged count law. This completes
the claims.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
