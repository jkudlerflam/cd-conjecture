# A wider interval window at fixed pin

**[Proved, fixed wall order and simultaneous spin limits.]**
Use the [24-pair source](FIXED.md) with $g_w=1$ and
first-order spectator. At either [charge-nine walk](NINE.md)
period 22 wall order and the [fixed-coupling conclusions](ORDER.md)
hold for sufficiently small $\lambda>0$ and sufficiently
large $U$. With $U\ge\lambda^{-6}$, the physical entropy
in a one-site invariant ground state satisfies
$$
           S(22\ell)=(3+o(1))\log\ell,\qquad
           1\ll\ell\ll\min(J,\lambda^{-1/2}) .
$$
One may first take the compatible thermodynamic limit.
In the same window a physical Gibbs state works if
$\ell T/\lambda^2\to0$. The
[thermal and finite-size results](THERMAL.md) hold with
the same spin chain and the changed scales below.
For example the quadratic thermal law (12) holds when
$\sqrt\lambda\ll T/\lambda^2\ll1$ at that choice of $U$.
There is no identification of a CFT with all couplings
held fixed.

## Price and error scales

Use the [comparison (10)](BLOCKS.md), now with
$$
 d_\beta=\lambda,\qquad\Delta=\lambda^2,\qquad
 \rho=\lambda^3+U^{-1/2},\qquad\eta=\rho/\Delta .
$$
In $A$ include in $j_2$ all scalar contributions with
the new prescription. This includes the virtual excited
wall and the scalar spectator returns. The constants
in (10) remain independent of ring length. The ordinary
period proof goes through directly because the bounded
source change affects neither the leading diagonal
contact nor the isolated bond costs. The spectator
still has size $O(\lambda)$ and the pin costs one.

For the sharper band comparison take the complete
regular lifts with **both** wall states. There is no
projection away of terms touching the excited label.
Use [the high rotation](ORDER.md#local-high-elimination)
with the bounded pin now in the order-one part.
On isolated valid walls keep its unit price for
$\Omega^\perp$. Include these prices with $H_0$.
Only high faults are used to pay discrepancies at this
stage. In particular, the terms through order two
on regular blocks are
$$
                   H_0+\lambda V+\lambda^2 D_2 ,
$$
where $V$ now includes both shift channels, their
adjoints and the full compressed spectator. The wall
self-return $D_2$ only needs its pinned entry on
perfect cells. The local high error is $O(U^{-1/2})$.

## Resolving the order-one gap locally

Keep the [two fixed outer walls](BLOCKS.md#rotating-shifts-of-a-good-pair)
for a shift. The input still has two ground paths
and all three walls pinned. In the output allow the
middle wall in either allowed label and add its pin
cost, zero or one, to the shifted two-path inverse
denominator. This accounts for every shift from
a perfect buffer.

For a spectator term use a single good path, its
initial pinned wall and the next pinned wall as a
right control. Include the internal spectator and
the possible flip of the initial wall against the
first free bit, with the right control unchanged.
The input space $P$ has the ground path and pinned
initial wall. The target $Q$ is the complement
within this valid path and the two initial labels.
Use the inverse of the shifted path plus initial
pin price on $Q$. This is uniformly bounded by
the path gap and unit pin cost. The ground-to-ground
piece is precisely the open spectator operator.

In each case take the anti-Hermitian generator
$QG^{-1}QVP-\mathrm{adjoint}$ on that controlled
block, using only its assigned moves. These generators
commute with the large high pieces since the two
endpoints are locally high-regular and the incident
high tests vanish. They need not commute with the
pin. Its full energy change is included in $G$.
The path next to a flipped wall depends only on
its location, so no exterior term changes.
In particular a prescribed right-control condition
on the exterior is preserved by $H_0$.

Combine all generators in the symmetric locally
colored product of the [original comparison](BLOCKS.md).
The expansion on the bounded terms has remainder
$O(\lambda^3)$ per site. The first-order term after
removing the open spectator on good cells requires
a coarse failure on each side. This follows by
matching every move out of a locally perfect pattern
to exactly one of the assignments above. Its cost
is absorbed in the coarse prices. Between two perfect
buffers the second order is the direct term and
ordinary reduced returns. A spectator move cannot
undo a shift. Two shifts must restore the same
middle wall. Two spectator moves through an excited
wall must flip that same pin. Through path excitation
alone they must restore the same path. An operator
inside the ground block gives no reduced return.
Thus all contributions, including the ones with
changed pin, are exactly the
[fixed-pin calculation](FIXED.md).

After subtracting the scalar and active link, every
unassigned order-two entry needs a coarse defect or
an excited spectator on at least one side. The
[local payments](BLOCKS.md#keeping-only-the-active-spins)
cost at most $O(\lambda^4/d_\beta)=O(\lambda^3)$
per site, leaving the claimed price scales.
This proves the revised (10) and the perfect compression.

## Transfer to the physical observations

The [trace comparison](THERMAL.md#trace-comparison)
only requires $\Delta/d_\beta$ small. In the spin
sample estimate of [the entropy proof](ENTROPY.md)
replace $\sqrt\lambda$ in $\mathbb E M/J$ by
$\Delta/d_\beta=\lambda$. The new small displacement
and spectator gates are still $O(\lambda)$, so their
entropy estimate holds since $\eta\ge\lambda$.
All large gates still preserve the translation
averaging argument. The active link and hence the
projector jumps, one-particle speeds and thermal
coefficients are identical. This proves the
claims with the displayed windows.

Codex GPT-6, 2026-12-19. Analytic proof. No independent
review.
