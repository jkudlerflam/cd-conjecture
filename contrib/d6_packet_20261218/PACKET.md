# Ring length in the six-state elimination

Use the [six-state bond](../d6_trimer_20261218/README.md) and the
[physical reduction](../d6_trimer_20261218/REDUCTION.md), including
all its notation. Fix $n$ and all controls other than $t$ with the
strict inequalities in [the spacing proof](../d6_trimer_20261218/SELECTION.md).
Write $b=n+3$, $L=bJ$, $\tau=h^2t^{20}$ and $\Delta=\tau t^5$.
There are constants independent of $J,t$ such that for $J$ large
enough and $Jt$ sufficiently small the following hold.

* The lowest $b2^{nJ}$ eigenvalues equal those of
  $J a(t)+\Delta K_J$ up to **$C\Delta Jt$** in ordered value,
  where $K_J$ is the direct sum over $b$ origins of the
  [leading spin code](../d6_trimer_20261218/BAND.md) with the correct
  parity twists. The remaining spectrum starts at least $c\tau$
  above this group.
* The component outside the bare sum of target codes of any
  normalized eigenvector in the packet has norm at most
  $C\sqrt J\,t^3$. For the normalized projection $v$ of a ground
  vector, $\langle K_J\rangle_v-\min K_J\le C Jt$.

Here $a(t)$ is a cell scalar. Use (1) of the reduction on one
triple and the first term of (4) per junction, times $\tau$.
Explicitly it is
$$
 a(t)=\tau\left[3\nu-\frac{2D^2}{h^2(U+D)}
                     - F_{\rm end}(t)\right],
$$
where $F_{\rm end}(t)$ is the positive scalar
$S_3^\dagger K_0(t)^{-1} S_3$ of one target junction, including
the conversions and excluding the turn. Different junctions
cannot interfere in this term. The definition is independent
of the number of cells. It is not an assertion about the exact
bulk energy at fixed $t$.

## Norm bookkeeping

The full gap estimate on the non-neutral compression in the
reduction loses at most $C L t^7$ from the source and marker terms.
This follows by the stated bond squares. The once-per-carrier
debits on the walks, switches and bridges are absorbed by the
carrier energy at small $t$ independently of $L$. Thus for
$|E|\le C_0 L t^7$ the restricted inverse stays bounded and its
compression to states with an adjacent carrier pair costs $O(1/U)$.
The same reasoning in the sectors of at least four carriers bounds
the excursion from two through four carriers by $O(Lt^7)$:
unit pair emission from two to four has norm $O(\sqrt L)$ by
the maximum row and column sum bound. Each output has at most
four adjacent emitted pairs to undo. Unit $V$ from zero to two
also has norm at most $\sqrt L$. These estimates only require
$Lt^7$ small.

Within exactly two carriers, after omitting the spectral parameter,
weak exchange and marker costs, all kinetic matrices have a bounded
number of incident entries in every row and column. In particular
$\|B_*\|=O(1)$, $\|L_1\|=O(k)$ and $\|H\|=O(1)$ for the matrix
of the separated block in (3). These bounds hold even on a tape
of length $L$. The full two-carrier inverse applied to $V$ has
norm $O(\sqrt L/U)$ by the block formula. Restoring the
$O(Lt^7)$ omitted terms changes its neutral quadratic form by
$O(L^2 t^7)$ in units of $\tau$, including the factor $k^2/\tau$.
The adjacent-block truncation and replacement on the emitted
images cost $O(Lt^7)$ in those units. For the separated block,
the operator expansions in (3) have remainder $O(t^6)$, hence
the return error is $O(Lt^6)$ because $\|Y\|=O(\sqrt L)$.
Thus through the terms of orders 1 and $\delta=t^3$ the whole
neutral return has remainder bounded by
$$
 C\tau (Lt^6+L^2t^7)\le C'\tau Lt^6 .                            \tag{1}
$$
This argument retains the mask-diagonal $Z_{\rm rem}$, of norm
$O(Lt)$ in scaled units, and the positive singleton term.

The leading spacing comparison has a constant gap in units of
$\tau$ independent of $L$. For $M\ge6$ any wrong mask pays at
least the minimum strict surplus divided by $R$ from the spacing
proof. The few-material bound gives a gap growing linearly for
large $L$. The zero-turn return changes by $O(Lt)$ in scaled
units when reinstating conversion, using the two-carrier gap.
All other nonsingleton changes are at most $O(Lt)$. This explains
the condition $Jt$ sufficiently small. On the packet window
the complementary neutral compression after Schur reduction is
therefore bounded below by a fixed positive multiple of $\tau$
after the spectral subtraction.

## The first leakage has norm of order square root of volume

Let $P_*$ project onto the sum of target words, inside the neutral
space. The order-one terms, including all conversions, preserve
$P_*$. This holds for the weak exchange as well. The coefficient
of $\delta$ in (2) of the reduction maps $P_*$ into the complement
with norm at most $C\sqrt L$, in units of $\tau$. Here are details
that avoid squaring a volume factor.

Fix one origin and expand the initial source as a sum over its
triples. A single summand of $Y_P$ or $Y_Q$ on that space is
bounded in norm independently of $L$ and changes only that
triple and at most one neighbouring datum. The low propagator
$K_0^{-1}$ fixes the remaining markers and the carrier count
of each intervening interval. Each occupied interval is confined
to the emitting junction and the two adjacent data gaps, or a
subset thereof. No spectator interval contributes any Hamiltonian
in this inverse. The order-$\delta$ insertions contain at most
one bridge and otherwise change no marker positions. A bridge
exchanges one head and a neighbouring marker. Even allowing the
head to enter the next interval, both subsequent occupied
intervals are contained in a bounded neighbourhood of the
initial triple. One may take radius $6b$ in physical sites:
the next intact triples on either side beyond the immediate
neighbours are untouched. The final absorption uses the two
heads and has support within two more sites. Its norm on this
range is bounded by the number of local source positions there
times a fixed constant. This reasoning includes the source
corrections at either end of the quadratic form.

Consequently each summand applied to the fixed origin has norm
at most a constant, and every non-target output has a marker
change in its bounded neighbourhood and none outside. Outputs
from disjoint neighbourhoods are orthogonal by comparing masks.
Squaring the sum therefore costs $O(L)$ by bounded overlap.
Summing over the fixed $b$ origins gives the asserted bound.
Together with (1) this bounds the physical off-block in the
neutral Schur operator by $C\tau(\sqrt L\,t^3+Lt^6)$.

The inverse on the non-target neutral block now costs $O(1/\tau)$.
Elimination changes the packet by $O(\tau Lt^6)$ in norm. On
target words the expansion after the one-turn term has error
$O(\tau Lt^7)$ from extra conversions, by summing bounded
two-tape terms. The ordered-eigenvalue assertion follows from
the Schur inertia argument of the reduction with (1). For
example one can take a window of fixed small radius times
$\tau$ about $Ja(t)$, since $\|\Delta K_J\|=O(\Delta L)$.
At the lower endpoint every eliminated block and the last
Schur operator are positive. At the upper endpoint the last
operator is strictly negative, with an additional fixed
fraction of the gap still available. This counts the entire
packet and excludes extra states below it.

The Schur eigenvector equations bound the discarded neutral
component by $O(\sqrt L\,t^3)$ and the non-neutral component
by $O(k\sqrt L/U)=O(\sqrt L\,t^{10})$ using the two-carrier
inverse above. Reconstruction in the higher sectors only
multiplies the latter by a bounded factor. Indeed their inverse
on the four-carrier source has norm $O(U^{-1/2})$ by combining
the full gap with the compressed $O(1/U)$ bound. For a projected
ground vector insert it into the last Schur equation and use
the ground eigenvalue approximation. This gives the asserted
$O(Jt)$ energy cost in band units. By linearity of expectation
the same bound holds for projected ground mixtures.
