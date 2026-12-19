# The prescribed-array comparison at order J

**[Proved.]** Use [(27)](RESERVOIR.md), in particular fixed
particle count, arbitrary uniformly bounded Hermitian contact
matrices on a common internal space, $s=J/t\downarrow0$,
and physical lengths tending to infinity first with limiting
density in $1/2\pm w(s)$ for any $w(s)=o(\sqrt s)$. Exact half
filling is included. The array may vary arbitrarily with
the volume. Let $h'$ be a second such array of size $N+q$
on a possibly different internal space and let $T$ be an
internal isometry, allowing passive registers. Pair all but
a bounded number of positions in each list, **preserving
cyclic order**, so that $h'_{k(i)}T=T h_i$ on all pairs.
Set
$$
      B_*= T^*\left(\sum h'_j\right)T-\sum h_i,\qquad
      \alpha=1/2-2/\pi^2 .
$$
For any ground vector of the first problem with internal
density matrix $\rho$ there is a trial for the second with
internal density matrix $T\rho T^*+o(1)$ in trace norm and
$$
 E(L+2q,N+q,h')\le E(L,N,h)-4q/\pi
                      +s\alpha\operatorname{Tr}(\rho B_*)+o(s).
                                                                    \tag{34}
$$
The displayed right side also bounds the trial energy.
The error is uniform at fixed bounds on the matrix norms
and the number of unpaired positions, **independent of all
intervening lengths**, including long translated pieces.
Neither minimum is taken over the particle count or over
other material arrays. The internal spaces can already be
restricted to invariant sectors.

A useful special case moves a single entry to any other
location preserving the order of the rest, with $q=0$
and $T=I$. The full sum is unchanged. Applying (34) in both
directions and iterating at exact minima gives
$$
       |E(L,N,h')-E(L,N,h)|\le s\,k\,\eta,\qquad \eta\to0,      \tag{35}
$$
if the two arrays differ by $k$ such moves. Here $k$ may grow
with volume. This comparison cancels the common bulk of
arbitrary inhomogeneous, noncommuting arrays. It does not
assert an absolutely summable connected expansion.

## Recovering the estimates on a prescribed spectral window

Use any fixed window $[E,E+C_0s]$ at the specified count with
$E=E(L,N,h)$. Uniform factorial tails were proved in
[RESERVOIR](RESERVOIR.md#long-gap-compression-at-fixed-count).
Put $\Delta=C_*(s^{2/3}+d(s))$ as in
[CHEMICAL](CHEMICAL.md), so $\Delta=o(\sqrt s)$ by (30).
In that proof the uncentered packet estimates on shells
$\delta\ge\Delta$ remain valid on this entire window. Indeed
use the two exponentials in [WINDOW](WINDOW.md), where the
combined growth now has rate at most $d(s)+(1+C_0)s$.
This still fits the decay of the packet. The output
compression has the same additional term of norm bounded
by $C_0s b_\delta$ as there.

We spell out which subsequent estimates need the lower
cutoff. Step 1 of [RATES](../vacancy_rate_20261218/RATES.md)
uses the uncentered estimate only at $\delta\gtrsim s^{1/20}$,
above $\Delta$. The other steps are applications of that
single-field estimate, gap moments, and neutral cut identities,
without a spectral comparison. Hence (1) there and the
[conditional contact estimates](CONDITIONAL.md) hold on
this prescribed window, including the bounds with gap moments.
In [LINEAR](LINEAR.md) insert a zero matrix or delete the test
matrix for the outgoing list as in (33). In the intervening
interval the successive matrix differences are precisely
$h_{i\pm1}-h_i$ up to the bounded endpoint terms. The constant
part telescopes for arbitrary matrices. The same grouping
and output compression therefore give (4) on
$\delta\ge\Delta$ with the additional spectral-window term
absorbed as above.

Only the **second** line of (5) is needed for
[KINETIC](KINETIC.md). The scales below $\Delta$ now
contribute $O(\Delta^2)=o(s)$ there by the trivial bound.
On higher scales (4) gives both the $O(s)$ bound and the
vanishing scaled tail, since the sum over dyadic scales of
$[\log(2+1/\delta)]^{-a}$ converges for $a>1$ and chart errors
vanish in the volume limit. This proves exactly the inputs to
(14). No inverse logarithmic improvement of the first line
of (5) below the new cutoff is required.

## One step and composition

First keep the internal space unchanged. Insert a single
matrix or delete one at a specified position. The estimates
just obtained give [(14)](KINETIC.md), [(18)](OUTPUT.md)
and [(20)](INTERACTION.md) on the prescribed window.
Indeed the cut and output calculations concern only charge
and the interaction calculation uses just the pairing away
from the change and the bounded matrix estimates.
Normalization and polarization as in the
[one-step proof](SPLICE.md#one-change) give (34) with
the incoming expectation in place of $E$ and $T=I$.
In particular at the minimum, applying this in both
directions gives
$$
 |E(L+2\epsilon,N+\epsilon,h')-E(L,N,h)+4\epsilon/\pi|
                                                     \le C s.  \tag{36}
$$
The constants in this bound are uniform for all these
one-step arrays, including the intermediate ones.

Delete each unpaired incoming entry. Insert zero matrices
in the unpaired outgoing positions. Keep the cyclic order
of all remaining entries and label by the specified pairing.
Cyclic rotations are merely a relabelling on the cover.
Thus all these steps act with $T=I$. Use (36) for the
successive prescribed minima in the
[projection argument of (24)](SPLICE.md#keeping-the-outgoing-state-usable).
The excess after a bounded number of steps is at most $C's$,
independently of the projection window constant at sufficiently
small $s$. Projection after each step to width $Ks$ costs
$O(K^{-1/2})$ in trace norm and can only lower the energy.
Taking $K$ large before choosing $s,L$ gives the claimed
errors after telescoping. Also make this projection before
the last internal change.

Now apply $T$ at the same length and count. All paired terms
intertwine and only boundedly many zero entries become new
terms. The single-contact estimate on the last prescribed
window evaluates these terms with factor $\alpha$ and
$o(1)$ error before multiplication by $s$. The earlier
projection errors affect only bounded matrix differences
in this calculation. No reverse comparison is needed
after changing internal space. This proves (34), including
for entangled input vectors. Applying the two one-move
inequalities to fresh minimizing vectors at every step
proves (35) without a growth restriction on the step count.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
