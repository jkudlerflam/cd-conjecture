# A smaller high scale suffices for the four-state comparisons

**[Proved.]** In the [full-space estimate](BLOCKS.md),
[thermodynamics and finite spectra](MATCHING.md), and
[physical interval entropy](ENTROPY.md), one can replace
the error parameter by
$$
             \rho_*=\lambda^3+U^{-1}.
$$
In [the fixed-coupling wall estimates](ORDER.md) one can
use $\epsilon_*=\lambda^2+U^{-1}$. In particular the
moving windows of width parameter
$\rho_*/\lambda^2=O(\lambda)$ already hold for
$U\ge\lambda^{-3}$. The same improvement applies when
the contact uses both wall labels, under the corresponding
lower-scale comparisons. All constants are for a fixed
member.

## Group selection for the mixed term

Set $t=\sqrt{\lambda/U}$ in the [high circuit](LOCAL.md).
The only portion of the local remainder there requiring a
new estimate is
$$
                         t\sum_{ij}[S_i,K_j].
$$
Indeed the higher terms from $UD$ and $\sqrt{U\lambda}W$
are of local size $O(Ut^3)=O(\lambda^{3/2}/\sqrt U)$.
This is $O(\rho_*)$ by the arithmetic-geometric mean.
The same estimate holds for the first changes in bounded
terms carrying at least one power of $\lambda$. The
remaining changes in $K$ are $O(t^2)$.

Every matrix element of $S_i$ exchanges the groups YX
and XY at $i$ and fixes all other groups. This remains
true with both wall labels and the rotated high tests,
since the inverse is block diagonal in the groups.
Each $K_j$ preserves the groups or changes one site,
by the [literal walk moves](../d4_domain_reader_20261219/ASYMMETRIC.md#eight-reversible-moves).
A product in **either order** has different $I_i=P_{YX,i}$
at its two ends. The other factor cannot turn XY back
into YX or prepare XY out of YX in one flip. Decomposing
into the two orders and the two orientations of $S_i$
proves the same vanishing of equal-indicator entries
for the commutator. All subsequent gates preserve
the $I_i$ and have bounded light cones.

Hence in the coded basis each such local term requires
an uncovered site in a fixed enlargement at at least
one endpoint. Here it suffices to use the [coarse
cells](CELLS.md#good-cells-and-diagonal-costs), allowing
all suffix bits. Indeed two perfect buffers with equal
exteriors of width at least a period have the same phase
and therefore the same central wall indicator. Take
buffers larger by a fixed amount to account for the
two-site readout and the local support.

Let $Q$ detect an uncovered site there. With nonnegative
amplitudes $v$ the entrywise absolute form of a mixed
piece is at most
$$
             C t\|Qv\|\|v\|
             \le \delta\|Qv\|^2+C_\delta t^2\|v\|^2 .
$$
Use a sufficiently small fixed $\delta$ and divide the
spacing prices among the boundedly many incident pieces
as in [the payment argument](LOCAL.md#spin-labels-and-local-payments).
The error is $O(\lambda/U)$, and the pieces vanish on
compression to the perfect subspace. This proves the
improvement to the form, compression and local matrix
estimates. The coarse unit prices used here are available
before imposing any smaller internal gap.

## Physical measurements and entropy

The [pattern proof](ORDER.md) now works in the coded
frame with $\epsilon_*$. The transfer through the small
high gates needs some care because $t$ itself can exceed
$\epsilon_*$. For any fixed local event of probability
$O(\epsilon_*)$ specified by the indicators, its
probability after undoing the circuit is still
$O(\epsilon_*)$. Indeed all gates except the high gates
preserve indicators. The projection conjugated by the
high gates changes in norm by $O(t)$ by its bounded
light cone. On a purification the norm of the projected
vector is thus at most $O(\sqrt{\epsilon_*})+O(t)$,
and $t^2\le\epsilon_*$. This works for a fixed number
of arbitrarily separated sites as well.

Read a phase from one anchor interval of $b$ indicators,
using an arbitrary default on failure. Its failure and
disagreement with any given further indicator both have
the just established small probabilities by common-phase
inference in the coded frame. Union bounds give error
$O(k\epsilon_*)$ for $k$ further indicators. In a
translation-invariant physical state the anchor's
relative phase law is within $O(\epsilon_*)$ of its
cyclic shift by comparing adjacent anchors. Averaging
the $b$ shifts therefore gives the uniform phase law
up to that error. This proves the claimed physical
improvement including the Bragg estimates. Exponential
momentum pairing only requires $t$ sufficiently small.

The spectral and thermal applications use $\rho$ only
in the two energy comparisons. In the entropy proof
the boundary and translation estimates also involve
$t$ directly. Along the improved windows
$U^{-1}\le\lambda^2(\rho_*/\lambda^2)$, so $t\le\lambda$
eventually. The omitted gates then cost $O(\ell\lambda)$
in trace norm as required, and
$\ell^2\lambda\le\ell^2\rho_*/\lambda^2\to0$.
This gives the same entropy conclusion.

Codex GPT-6, 2026-12-19. No independent review.
