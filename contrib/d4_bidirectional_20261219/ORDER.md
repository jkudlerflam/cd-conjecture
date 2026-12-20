# Physical wall order despite two-way motion

**[Proved, fixed couplings.]** Choose a [two-route bond](HANDOFF.md)
with the original swap strengths or the
[contact prescription](CONTACT.md). Take zero group field,
$\mu>0$, strict length selection by a positive comparison
slope, and the isolated selected path of even length $n$
as in the examples. Put
$$
  b=n+4,\quad a=(E_n+\mu)/b,\qquad
  \epsilon=\lambda+U^{-1/2}.
$$
For all sufficiently small positive $\lambda$, sufficiently
large finite $U$ and $1\le g_w\le\sqrt U$, the physical wall
indicator $I_i=P_{YX,i}$ has period $b$ order. In particular
this gives **period 22** at both [eighteen-bit points](NINE.md).
Constants may depend on the fixed path and parameters other
than $\lambda,U,g_w$.

More precisely, write $\mathfrak e$ for the thermodynamic
ground energy per site and $E_L^{\rm phys}$ for the minimum
on an unrestricted periodic ring. For all sufficiently long
rings,
$$
 \begin{aligned}
     |\mathfrak e-a|&\le C\epsilon,\\
     |E_L^{\rm phys}-L\mathfrak e|&\le C\epsilon && (b\mid L),\\
     E_L^{\rm phys}-L\mathfrak e&\ge c &&(b\nmid L).
 \end{aligned}
$$
On compatible rings, joint wall measurements on any $k$
bonds in any translation-invariant ground state differ in
total variation by at most $C k\epsilon$ from one uniformly
translated period-$b$ word with a single one per period.
The estimate is uniform in all separations. The uncentered
wall correlation in a compatible translation-invariant limit
has Bragg mass $1/b^2+O(\epsilon)$ at each $2\pi j/b$.
For the counts $N_p(u)$ of levels through $E_L^{\rm phys}+u$
in lattice momentum $p$, with multiplicities,
$$
       N_p(u)\le N_{p+2\pi j/b}(u+C e^{-\gamma L}),
       \qquad b\mid L,\quad 0\le u\le c_1 .
$$
This result concerns ordering and momentum copies. The
payload at fixed couplings can still be interacting.

## Local high elimination

Use the [two-direction rotation](MATCHING.md#local-elimination)
with large parameter $\sqrt U$, high penalty $D$ and
bounded source $W$ equal to the actual coefficient of
$\sqrt U$. Include both adjoints. In the original version
both source columns have factor $\sqrt\lambda$. In the
contact version the factors are $q,\lambda/q$.
The action on a locally regular input swaps the groups
and creates two adjacent singleton runs. The column
amplitudes affect neither the bounded inverse cluster
nor the identity $[D,Z_i]=W_iP_i$ of that rotation.
Thus conjugation by the local gates of size $O(U^{-1/2})$
gives on the locally regular blocks the bounded direct
terms and the negative high return **including** adjacent
swaps. Here and below local bounds mean fixed support and
incidence, with constants independent of the ring and
the three varying parameters.

For detail, set aside the pin $g_w R$ during this expansion,
where $R$ is the sum of $P_{YX}(I+Z\otimes Y)/2$.
Use the isolated-bond labels of the
[high cost construction](../d4_crossings_20261219/LOCAL.md#spin-labels-and-local-payments)
with $\Omega$ and its orthogonal allowed partner at YX.
The isolated pin commutes with the high test by two
Pauli anticommutations. Use a common eigenbasis also
on the forbidden part. At a nonisolated YX the pin
is positive with a nearby singleton at both endpoints.
It can be retained with its absolute matrix bounded by
the local high prices since $g_w\le\sqrt U$.
The first commutator of the pin with the small gates
has coefficient $O(g_w/\sqrt U)$ and zero entries
between locally high-fault-free endpoints. Indeed the pin
preserves local regularity and the generators go between
regular and faulty configurations. Higher terms have
local size $O(g_w/U)$.

The remaining order-$\sqrt U$ pieces require a nearby
high fault at both endpoints. They are paid by a fixed
fraction of the local high prices $U$ on singleton and
isolated wrong events. All bounded discrepancies from
regular-block lifts, including the first pin commutator,
require one at **at least one** endpoint. The linked
absolute-matrix estimate pays them by another fraction
and $O(1/U)$ per site. The entire local error including
the Taylor tails is therefore $O(U^{-1/2})$. An isolated
wall in the other allowed state retains its pin price
$g_w$. All these statements hold termwise after local
grouping with the donated prices.

## Which terms have order one

The ordinary walk, mass and price have exactly the
[lifts on wall intervals](../d4_crossings_20261219/CELLS.md#a-walk-with-exact-wall-positions).
In the contact version the only further bounded terms
of order one come from the compensating head diagonal
and the return of the head source by itself. Even before
pinning the walls the latter has the
[same-bond table](CLASSES.md#rank-and-the-return-table)
on **both** allowed wall labels. The adjoint of that
column kills an allowed YX and any hop of a two-site
run requires the other column as well. Consequently
the order-one correction on every valid interval is
exactly $v$ at either endpoint for species zero and
$99v/65$ once on the zero-bit interval for that species.
Lift this nonnegative cost using an isolated allowed
head and testing which adjacent runs have length two.
It uses only groups and that head label. The original
version has zero such correction.

All other bounded interactions have local size $O(\lambda)$.
This includes the wall shifts, unpinned return terms and
the spectator, so no exact conservation of wall positions
is used for them.

## Applying the fluctuating pattern criterion

Subtract $a$ per site and use the
[cell decomposition](../d4_crossings_20261219/CELLS.md).
On bounded valid gaps simply replace the path by the
one including the contact. Strict spacing gives the
same lower bound $(-s-a)\ell$ on every wrong length
$\ell$, with $s$ the comparison slope. On long gaps
the extra head charge is positive diagonal, so keep
it separately with the same absolute bound by nearby
long sites. The bounded invalid terms still receive
fractions of high prices. The coding rotates the
selected ground basis to position zero, species zero
and arbitrary suffix spins. It preserves every wall,
as well as its isolation and label, and all high
prices. Its bounded gates commute with the high and
pin pieces separately. Thus the high payments above
remain local in the coded basis.

This gives exactly the
[local cost hypotheses](../small_marker_order_20261219/ORDER.md#the-hypotheses-and-conclusion)
with error $C\epsilon$. The costs include the high
prices, the isolated wrong allowed pin, the bounded
gap failures and the long sites. Retain a fixed
fraction of each after donations. They bound below
a constant times the number of uncovered sites.
The perfect configurations are decorated copies of
$(YX)_\Omega H_0 Y^n$. The wall positions determine
their phase in a perfect buffer. The required schedule
freedom holds by coloring finite powers of the ring
with more colors than the degree for each gate layer.
The fixed physical interaction has a thermodynamic
density by the bounded energy cost of one cut.

The criterion and [its wall-indicator application](../d4_crossings_20261219/ORDER.md#local-estimates)
now give the energy, common-phase and Bragg conclusions.
The wall is a two-site test, so enlarge the buffers by
one site. Only the first small gates change the indicator
on undoing the circuit, costing $O(k/\sqrt U)$ for the
joint measurement. For momentum copies use the same
[interval matrix estimates](../d4_crossings_20261219/ORDER.md#momentum-replication).
The local absolute bounds control the price sums on
unions of intervals and a sufficiently long fixed bad
interval forces a positive interior price. Every move
changes at most a fixed number of indicators, including
the new wall shifts. Thus the [exponential localization
argument](../marker_exponential_20261219/MOMENTA.md)
applies with the small-gate sum $O(L/\sqrt U)$ in the
physical momentum step. All assertions allow the
couplings to stay fixed as $L$ grows.

Codex GPT-6, 2026-12-19. Analytic application of the
linked results. No independent review.
