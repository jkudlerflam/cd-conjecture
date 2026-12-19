# Thermodynamic comparison for all three rank-one changes

**[Proved.]** Use any of the following four-state
nearest-neighbour variants. Fix the path, even $n$,
spacing margins, wall parameters, $e>0$ and $\tau$
as in the respective construction. Set $b=n+4$,
$\Delta=\lambda^2$, $\nu=\lambda$ and
$\rho=\Delta h+1/U$ with

| Model | $h$ | Active transfer |
|---|---:|---|
| [Positive, fixed axes](FIXED_AXES.md) | $\lambda$ | $(12)+\tau u_nu_0^t$ |
| [Signed, one varying axis](ONE_AXIS.md) | $\sqrt\lambda$ | $(13)+\tau u_nu_0^t$ |
| [Signed, two varying axes](TILT.md) | $\lambda^{1/5}$ | $(13)+\tau u_nu_0^t$ |

Use the [active parity and link convention (15)](TWO_BLOCKS.md#reference-on-the-suffix)
in **all** rows, with the corresponding joint determinant.
The following estimates hold uniformly in ring size
for sufficiently small $\lambda>0$ and large $U$.

* The [fixed-coupling order theorem](WALLS.md) holds
  with $\epsilon_*=\lambda^2+1/U$, including physical
  wall probabilities, Bragg masses and momentum
  replication. For the energy centering take $j_1$
  to be the scalar part from the non-exterior selected
  contact at the actual source and $\kappa=\lambda$.
* The [full-space bound and compression (14)](TWO_BLOCKS.md)
  hold with the indicated $\rho,\nu,\Delta$. Here $j_2$
  includes the extra spectator return in the one-axis
  case. Thus the [thermal bound (16)](TWO_LIMITS.md)
  holds before any hypothesis about crossings.
* With $N>0$ simple zeros of each slope sign and no
  others, all [moving windows](TWO_LIMITS.md#general-comparison-and-finite-spectra)
  hold with $\xi=h+1/(U\lambda^2)\to0$. In particular
  the ground-state entropy on $b\ell$ sites in a
  compatible translation-invariant thermodynamic
  limit is $(N/6+o(1))\log\ell$ when
  $1\ll\ell\ll1/\sqrt\xi$. For
  $\sqrt\xi\ll T/\Delta\ll1$ the per-cell free energy
  drop from zero temperature is
  $(\frac{\pi}{24}\sum_r|v_r|^{-1}+o(1))T^2/\Delta$
  using the velocities of the modified links.

The signs in the transfer do not assume positivity
of a determinant. These estimates do not establish
any new crossing count at nonzero $\tau$, or a
fixed-coupling conformal limit.

## Through the order-one gap

Use the [two-label wall comparison](WALLS.md). Both
group rotations are on-site conjugations of the high
tests. All estimates on the high gap, group changes
and the [mixed high term](SCALES.md) are uniform for
the bounded angles and columns here. Keep their actual
values in the negative return. In rotated wall and
phased head coordinates the order-one comparison,
including its diagonal coarse prices and the coded
paths, is unchanged.

Modify the first-order lift only as follows. Keep
spectator bonds on two free data sites as before.
Group those touching a wall with its contact $J_i$,
compressing the wall Pauli to its two allowed labels
with the same isolation tests. At a touching head
the term vanishes, since the adjacent spin flip
changes XY parity. Otherwise the data bit belongs
to the incident path. The wall Pauli has zero selected
matrix element by the one-site Bell mean. These pieces
have exactly the supports allowed for $J_i$ on two
available paths and the central wall. The lift on
unavailable paths is still local since only the
adjacent data site and a bounded set of boundary
tests are needed. Discrepancies from regular compression
require a nearby high fault as in the original lift.

Use the same local inverse gates at the actual
parameters, with all perturbations weighted by
$\lambda$. After this rotation there is no first-order
matrix element between the indicated ground block
and its complement on each supported piece. Subtract
$\lambda(j_1+f_0)$ per cell and diagonalize $F_0$
in the suffix. Apart from the diagonal spectator costs,
one extra ground-block operator remains per link.
It is the [direct exterior compression](TILT.md#projecting-the-two-exterior-bits)
**before** projecting onto the spectator ground
words. Include it between consecutive coarse good
cells. The missing pieces and all first-order pieces
on excited blocks need a coarse failure nearby at
both matrix endpoints, just as in
[the two-label proof](WALLS.md#the-first-weak-coefficient).
The extension to coarse good cells tests the two
paths and their starting walls. The added test
on the outer starting wall is preserved by the
ground-block link, so its failure also holds on
both endpoints of a missing piece.

In the order-two commutators one may now use the
limiting columns and angles at local cost
$O(\Delta h)$ by smoothness. In a perfect buffer the
projection to retained words is given by the local
returns in the respective fixed-ring proofs in the
table. The assignment in [the two-label calculation](TWO_BLOCKS.md#matrix-estimate)
still applies, since only the contact at a given wall
includes the spectator bonds flipping that wall.
These returns give the original link, prior to adding
the rank-one term, and a scalar. Terms at order
$\Delta$ with a missing retained flag at one or both
endpoints are paid below.

## Resolving the smaller gap locally

Write $V$ for the remaining direct exterior operator,
including its energy scale. Its compression to the
retained words is exactly the extra link times
$\Delta$ to error $O(\Delta h)$ by the corresponding
projection formula. To control its other entries,
let $Q$ detect a missing retained cell in the local
buffer. For a residual of size $d$ with at least one
such endpoint the entrywise absolute form is bounded by
$$
       C d\|Qv\|\|v\|
            \le \delta\lambda\|Qv\|^2
                 +C_\delta d^2\lambda^{-1}\|v\|^2 .
$$
The first part can be paid by a small share of the
coarse and spectator prices. The remaining error is
$O(\Delta h)$ for $d=O(\Delta)$, covering the fixed
axes and the order-two residuals in every row.
In the two-axis case $d=O(\lambda h^3)$ also works
since $\lambda h^6=\Delta h$.

For one varying axis write $V=\lambda h V_1+O(\Delta)$.
Here $V_1$ is the sum of the $L_X\otimes R_X$ terms
including $-A d_0$ from [the one-axis proof](ONE_AXIS.md#return-through-the-spectator-gap).
The preceding estimate at size $\lambda h$ would
cost a full order $\Delta$. Instead make one more
bounded-depth rotation. On each consecutive coarse
good pair take $D$ to be the two diagonal spectator
costs in units of $\lambda$, $P$ their joint kernel
projection, $R$ the inverse on its complement extended
by zero. Use generator
$$
                   h(R V_{1,i}P-P V_{1,i} R)
$$
on that pair only and zero on failure. Apply the
same forward and reverse half-step schedule as for
the larger gap. This acts on the free suffixes
alone, controlled by coarse tests. It preserves
all wall indicators and coarse prices. The
order-one Hamiltonian in the lift commutes with
these gates, since each good path is in its
ground multiplet and the endpoint conditions and
all neighbouring gap tests are preserved. Local
residuals requiring coarse failures at both endpoints
keep that property on enlarged supports. Earlier
high terms paid by the mixed-term estimate still
have unequal wall indicators, and high faults
are preserved. The rotations can therefore precede
the respective price payments.

The order-$\lambda h$ coefficient now acts in the
excited pair block alone because $P V_{1,i}P=0$.
Its absolute form costs at most $C\lambda h\|Qv\|^2$
locally, paid by a small fraction of the prices.
The projected second commutator combination through
order $\lambda h^2=\Delta$ gives the negative return
through the spectator gap. Indeed the other cells
remain in their ground words after a single insertion,
so $R$ includes the whole intermediate energy for
this return. Only coincident links can contribute by
the separate parity changes. The resulting scalar
is precisely the one in the one-axis proof. Include
it in $j_2$. All other terms here are either covered
by the $d=O(\Delta)$ estimate or bounded local
remainders $O(\lambda h^3)=O(\Delta h)$, including
the rotation of the original second-order terms.

## Consequences of the estimates

The payments have bounded incidence and can leave
fixed positive fractions of all coarse and internal
prices. They vanish between perfect retained
configurations. Together with the high remainders
this proves the claimed lower bound and compression.
For wall order include the entire bounded interaction
of order $\Delta$ in the error. The [internal-cost
criterion](../small_marker_order_20261219/DECORATIONS.md)
applies with the original diagonal costs, since the
additional gates change neither their cell definition
nor the zero-cost word used in the comparison. All
local estimates also hold for absolute entries,
so the momentum argument and the [physical indicator
estimate](SCALES.md#physical-measurements-and-entropy)
apply.

The thermal and spectral proofs use only (14) and
the specified reference. For [the physical entropy
argument](TWO_LIMITS.md#interval-entropy-in-the-physical-frame),
the one additional layer of small gates has bounded
depth and local size $O(h)$. Omitting it before
translation averaging changes the interval entropy
by $o(1)$ by the same trace norm and continuity
estimate since $\ell^2 h\le\ell^2\xi\to0$.
The rotated labels are included in the bounded
cell gates. This proves all stated windows.

Codex GPT-6, 2026-12-19. No independent review.
