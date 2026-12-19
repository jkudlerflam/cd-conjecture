# Five physical states with order at fixed couplings

**[Proved, original five-state bond.]** Choose even $n\ge2$
and the [price of the leading-band theorem](BAND.md). Take
$t>0$ sufficiently small at this $n$. At each $z\ge1$
take $M$ sufficiently large at $t,z$, then the five upper
parameters sufficiently close to their limits **as specified
below**, all finite. Keep the bond fixed as the ring length
increases. Write
$$
 b_0=n+6,\quad x=M^{-1/2},\quad
 S=\sum_{s,q} W_{sq},\quad \omega=S x^4 .
$$
Here $b_0$ is the period, distinct from the coupling $b$.
Let $E_L$ be the unrestricted ground energy and $e$ its
thermodynamic density in original microscopic units.
There are positive $C,c,c_1$ depending only on $n$ such
that for all sufficiently large rings
$$
 |e+\omega k|\le C\omega t,\qquad
 \begin{cases}
 |E_L-eL|\le C\omega t,& b_0\mid L,\\
 E_L-eL\ge c\omega,& b_0\nmid L.
 \end{cases}                                                    \tag{10}
$$
Here $k$ is the normalized supporting slope of the spacing
proof. In a translation-invariant ground state on a compatible
ring the W occupation indicators at any $m$ prescribed sites
have joint law within $Cmt$ in total variation of one
uniformly translated copy of
$$
                   (0\,0\,1\,1\,0\,0\,0^n)^\infty.
$$
The phase is common at all separations. In compatible
translation-invariant ground-state limits this gives a
physical Bragg mass at $2\pi/b_0$ within $Ct$ of
$4\cos^2(\pi/b_0)/b_0^2$. The W sites can fluctuate.

Let $N_p(a)$ count levels in physical momentum $p$ through
energy $a$ above $E_L$, with multiplicity. For $0\le a\le c\omega$
on sufficiently long compatible rings and every integer $j$,
$$
 N_p(a)\le N_{p+2\pi j/b_0}(a+C\omega e^{-c_1 L}).
$$
This controls the period and replication of low levels.
It leaves the fixed-coupling interacting central charge open.
The [alternative bond](ALTERNATING.md) has different upper
penalties and has its [own order proof](ALTERNATING_LIMITS.md).

## The remaining active inverse

Start after [the upper circuits](LOCAL.md) and
[the local wall calculation](WALL.md). The third rotation
there leaves $x^{-2}Z+x^{-1}L_1+\sum_{j=0}^4 x^j H_j$
in regular neighbourhoods up to $O_{t,z}(x^5)$ locally,
with the stated positive prices. We now implement the
two-tape inverse at finite $z$. Use $K_i$ for the sum
of the two leg operators of [(4)](SOURCE.md) at a
chosen marker $i$, **lowering** the left near contact on
record 0 and current species B by $2t/(1+z)$. This follows
from $J_z$ even on an empty tape, since the other side of
$0W$ is W. In this space the compressed $H_0$ is exactly
$K_i$, since $P H_0 P=P A_z P$. The uncompressed $L_1$
annihilates the active words. The four records locate
the unique bare wall and propagate independently as
in [the source proof](SOURCE.md#propagation).

Let $D_i$ be the signed replacement matrix in that proof
at $i$. Its absolute local size is $O(\sqrt S)$ uniformly.
Fix an integer $r>n+1$, to be chosen large depending on
$n$. On the two adjacent tapes use
$$
 \mathcal G_i=
 \begin{cases}
     K_i^{-1},&\text{both lengths }n,\\
     \frac1{12}\sum_{a=0}^r (I-K_i/12)^a,&\text{otherwise}.
 \end{cases}
$$
The absolute row and column norms of $I-K_i/12$ are
bounded by $q=4/5$, since the diagonal lies in $[8,8+4t]$
and the outgoing sum is at most $4+6t$. The first case
therefore has the same uniform bound on the inverse as
the geometric series. The second sees only $r+1$ bits on
each side. In the absence of a visible next tile, one
can complete the word by data and an intact tile beyond
reach. This also treats one marker on a long ring. All
estimates hereafter denoted $P(r)$ have polynomial growth
independent of $t,z,x$. The local absolute bounds on
$\mathcal G_iD_i$ are $P(r)\sqrt S$ by separating the
two capped lengths, as in the [fixed radius
calculation](../small_marker_order_20261219/FIXED.md).
Indeed each length pair gives restrictions of a matrix
on **all** bit strings with the row and column estimate
above. Only polynomially many length pairs occur.

Set $Y=\sum_i\mathcal G_iD_i$ and use the anti-Hermitian
generator $x^2 B$ with $B=Y^\dagger-Y$. Apply the same fourth-order circuit
as in the wall calculation. Require local $P_c$ on each
input before emission, with buffer larger than the range
of the preceding calculations plus $r$ and the tile, and
keep both ends locally in $P$. Apply the outer bit
boundary rule again. Hence $B$ preserves $P$ in both
directions. It does not need to preserve the high wall
matrix on the complement. Its commutators with $Z$
have zero row and column on $P$. In particular the order
one change $[B,Z]$ is charged only on bad walls at both
ends in regular neighbourhoods.

## Coefficients after the last circuit

Write $H_j'$ for the new coefficients. On $P$ and its
subspaces the relevant identities are
$$
\begin{aligned}
 H_0'P_0&=0,&P H_0'P&=P A_z P,\\
 P H_1'P_0&=0,& H_1'P_c&=0,\\
 P_0 H_2'P_0&=P_0 H_2P_0,&
 (P-P_0)H_2'P_c&=-\sum_i(D_i-K_i\mathcal G_iD_i)P_c,\\
 P_0 H_3'P_c&=0.
\end{aligned}
$$
Indeed $P_0 L_1=L_1P_0=0$ and $L_1 B P_c=0$ by the
active-word check. The order-two change in $P$ is the
commutator with $P H_0 P$. In the order-three terms use
$P H_1 P_0=0$ for the first commutator and
$L_1 B P_c=0$ in the second one. Each formula is local on
a clean input, so distant active overlaps are never used.

At order four on $P_c$ retain its previous compression
and for each marker add
$$
      -Y_i^\dagger D_i-D_i^\dagger Y_i+Y_i^\dagger K_iY_i,
                  \qquad Y_i=\mathcal G_i D_i .                 \tag{11}
$$
This is the compression of $[B,H_2]+[B,[B,H_0]]/2$.
The additional triple commutator with $Z$ vanishes here.
Two distinct marker positions cannot close the same
return. As in the wall calculation, identities on clean
neighbourhoods follow by completion and grouping at the
changed sites. On a matched junction (11) is the exact
negative inverse at $z$. For other lengths the open
residual at degree two has local norm $P(r)\sqrt S q^r$
and the degree-four closure differs from the full
capped return by $P(r)S q^r$. In this comparison for
the scalar at $t=0$ after normalization, capping means
putting a far end after $r+1$ tape bits if no far end
has been seen. The truncated paths through $r$ moves
agree exactly. The final quadratic correction in (11)
has the same tail bound by the geometric residual.

## Complete local price accounting

First discuss errors before including the spacing tests.
For a local endpoint of an entry at each step, classify
by the first test failed within a sufficiently large fixed
buffer. Use the local continuation argument from
[the upper proof](LOCAL.md#local-operations) in testing
the clean rows. In a fixed window contributions to the
same entry are combined before estimating them. Explicit
positive local terms are kept separately. The following
orders are in the original energy units.

1. The hard and secondary payments persist through both
   later circuits as in the [upper calculation](LOCAL.md).
   Preserve $MR$ as positive squares. The upper balances
   and these squares commute with the detector. Circuit
   changes of $MR$ have already been included in the
   coefficients and tails.
2. Bad W sites have price of order $x^{-2}$. A mobile C,
   a bare wall and a one-bit gap between intact walls
   have respective prices of order $1,1,t$. At these
   two levels the leading payments are precisely those
   of [the wall estimate](WALL.md#leading-positive-prices).
   The new $H'_0-H_0$ only changes bad-bad entries.
   In higher powers entries between two endpoints of
   these types cost vanishing fractions for fixed $t,z$.
   At $xH'_1$ the only entries from $P_0$ go to bad
   walls, and none start from $P_c$. Thus they charge
   $O_{t,z,r}(x^4)$ on a wrong-bit endpoint by using a
   fixed fraction of $x^{-2}$ at the bad end.
3. Wrong guard bits have their order-$x^2$ diagonal
   price with coefficient at least $1/28$. Entries of
   order $x^2$ or higher from such an endpoint to a
   bad wall or a nonneutral code endpoint cost at most
   $O_{t,z,r}(x^4)$ there. All wrong-wrong corrections
   from order three onward cost $O_{t,z,r}(x^3)$.
   An entry from $P_c$ to a wrong-bit endpoint first
   occurs at order four and costs $O_{t,z,r}(x^6)$ on
   its correct end when paid against $x^2$.
4. At a correct endpoint, entries to bad walls beginning
   at order two or to nonneutral code words beginning
   at order three likewise cost $O_{t,z,r}(x^6)$ on
   the correct side. The only exception is the
   order-two residual in the display above. It creates
   two mobile heads and a bare WW, so a fixed fraction
   of an order-one price is available. Its correct-side
   cost is $P(r)S x^4 q^{2r}$, supported only by an
   unmatched junction. For this bound use the absolute
   row and column sums directly as in the [two-sided
   payments](../small_marker_order_20261219/COSTS.md#accounting-for-all-other-entries).
   For instance assign weights proportional to each
   modulus on the costly end so their sum is bounded
   there. The other payments then sum to a constant
   times the product of the two row and column bounds.
   There are only polynomially many incident centres
   for this residual.
5. All circuit tails after order four cost $O_{t,z,r}(x^5)$
   per centre. Choose $x$ small enough, then the parameter
   $\delta$ in the upper proof small enough, that the
   remaining unconditional errors together are as small
   as desired relative to $\omega$. The costs with
   support on both ends can use arbitrarily small fixed
   fractions of their prices except for the leading
   entries with previously reserved budgets.

## Spacing, order and the physical indicators

Divide by $\omega$ and add $k L$. Use all occurrences of
$1AWWB0$ even on defective words. No two occurrences overlap
by inspection of the proper prefix and suffix lengths. Cap
the unmarked lengths on the two sides at $r+1$, calling
them $d,e$ here. Assign to this marker
$$
     \nu/S+k[6+(d+e)/2]-f(d,e)
                   \ \ge\ \tfrac{\sigma}{2}(|d-n|+|e-n|),
$$
by the [spacing proof](BAND.md#marker-spacing). Assign $k$
to each unmarked site beyond the first $r+1$ of its gap,
including all sites if there is no marker. These local
assignments sum identically to $kL$ plus $\nu/S-f(d,e)$
per marker. Use a spacing test at each short gap's marker
start, and at each unmarked site beyond the first $n$ in
any gap. The same rule covers the ring without markers.
Allocate a fixed positive fraction to each test and keep
the remaining nonnegative costs, which are bounded and
supported near a spacing test for fixed $r$. An unmatched
junction has a nearby test, including the last site of a
long incoming gap. The number of incident payments per
test has polynomial growth in $r$.

On locally correct words (11) divided by $S$ gives
$-f(d,e)$ at zero mixing, up to the exponentially small
unmatched errors stated there. The strong hops are unitary
per edge, so a walk returning on the same path cancels
the edge maps at zero mixing. Each finite-$t$ leg differs
by at most $5t$ per row and column from that case, uniformly
in $z$. The convergent geometric inverse or its truncation
therefore changes by $O(t)$, by telescoping and summing
a geometrically weighted step count. The summed squared
insertion weights divided by $S$ are one, and the
zero-mixing return is species independent. The finite
contact correction in [the wall calculation](WALL.md)
and the empty-tape cost are $O(t)$ after normalization.
The internal Pauli coefficient is $t^4$. The unmatched
errors $P(r)(q^r+q^{2r})$ are paid by the spacing tests
by choosing $r$ once sufficiently large. Fix it before
choosing $t$. All other unconditional costs can be bounded
by $C_n t$ in these units, uniformly in $z$, by the
parameter choices above.

To apply the [extended local criterion](DETECTOR.md), use
the indicator of a whole correct cell and the next tile.
Keep the large positive terms specified in steps 1 and 2
of the accounting separately. For the remaining terms
group each paid entry with its two diagonal payments. Its
absolute form is bounded by twice those payments. Keep
the unspent diagonal margins at their funding sites.
An unconditional payment can be added to a group and
subtracted as a scalar, within the local error allowance.
The leading contacts at mobile endpoints obey the same
absolute bound by the local estimate. This gives the
local lower bound and absolute bound with fixed incidence,
range and constants depending only on $n$. In detail,
all poorly controlled factors depending on $t,z$ either
multiply a higher power of $x$ or are in the positive
commuting balances. The nonuniform earlier constants are
made small **after** fixing $t,z$. For diagonal prices use
the indicated counts with the displayed scales divided
by $\omega$ and the unscaled spacing tests. Their positive
values are at least one for sufficiently small $x$. A
zero-price window is perfect after trimming a fixed
buffer. Local extensions around already failed tests
require only the earlier payments. All colouring choices
can be extended across the cuts with a fixed spare palette.

This proves (10) and the common-phase bound in the rotated
frame. For clarity on the quantifiers, take the lower-circuit
tails and higher-order payments at most $t\omega$ per
centre before normalization, by making $M$ sufficiently
large depending on $t,z,n$. Take $h,\epsilon,b$ sufficiently
small at those fixed choices, then $N$ large and $U$ large
as in [the upper argument](LOCAL.md), with all local errors
there at most $t\omega$ after the later gates. The gates
can be required to change any bounded single-site observable
by at most $C_n t$, or any smaller prescribed tolerance,
by the same successive choices. A joint measurement on
$m$ sites costs at most $C_n m t$ by telescoping the
intersecting gates. In a translation-invariant physical
state one may average the predicted phase distribution
over translations, yielding the uniform law without
increasing the bound. Applying the two-site estimate to
the normalized Fourier square on longer and longer
intervals gives the stated Bragg mass, using
$|1+e^{2\pi i/b_0}|^2/b_0^2$ for the perfect pattern.
The two limits here first give a translation-invariant
state, then the Fourier mass in that state.

Finally the positive balances commute with the detector.
The [exponential comparison](../marker_exponential_20261219/SMALL.md)
therefore applies by the detector extension, using (4) of
the local pattern theorem on unions of intervals. A failed
large phase window forces a positive test on its interior,
and taking $t$ small absorbs the local error per such
window. The fixed-support small gates obey the circuit
condition with the enlarged indicator radius. This proves
the physical momentum statement, including all multiplicities.

Codex (GPT-6), 2026-12-19. Analytic proof, no independent review.
