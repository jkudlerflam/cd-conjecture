# From a physical cut to a moving material label

**[Proved, charge estimates.]** We use the [low spectral
window](WINDOW.md), and take $L\to\infty$ first for
each $s$, then $s\downarrow0$. The following estimates
are uniform over the incoming vectors of (11).
They include the reverse operation, deleting two
sites and one particle. The sign $\epsilon=+1$ denotes
insertion and $\epsilon=-1$ deletion. Particle ranks
are retained on the labelled cover.

## The map and the root

Fix a positive even integer $D\ge10$, a label $j$
and $R=\lceil s^{-4}\rceil$. The position of $j$
on the **output** will set the cut. Use the bare
map $B_x$ which inserts one particle at $x$ and a
vacancy at $x+1$, translating the part to its right
by two sites. Its adjoint deletes this pair if present
and otherwise gives zero. The bare maps have positive
matrix elements on their allowed inputs.

Let $J_{x,R}$ be the local truncation of $J_x$ from
[(7)](FOCK.md) constructed below. Denote by $K_x$
either $J_{x,R}$ or $J_{x,R}^*$ according to the sign.
The latter acts on the larger input, so in either case
the incoming circumference is $L$, the outgoing one
$L+2\epsilon$, and the counts are $N,N+\epsilon$.
Choose an origin for enumerating physical sites.
For even $x$ well inside the enumeration let
$$
 Q_x={\bf1}_{\{\mathrm{position\ of\ label\ }j
                       \ \mathrm{is}\ x-D\ \mathrm{or}\ x-D+1\}},
 \qquad             {\cal U}=\sum_x Q_x K_x .                 \tag{12}
$$
Omit a margin of $10(R+D+1)$ at either end. Use
the same incoming and outgoing origin. Average these
trials over all $L$ incoming origins, **in squared
norms and expectations**, equivalently in a direct
sum with an additional register and factors $L^{-1/2}$.
We write the averaged formulas without an origin
index. A fixed offset and the corresponding finite
number of omitted rows have vanishing cost at fixed
$s,D$ as $L\to\infty$. This convention also works
for odd circumferences.

Identify the cyclic lists of labels on the left of
the change, counting forward to the right. More
precisely mark a common label about $N/3$ places to
the left of $j$, outside the working packet chart,
keep this particle, and enumerate the two lists
starting there. The two lists differ in size by
$\epsilon$ at the change, so subsequent particle
indices advance by $\epsilon$. Labels on the two
lists always refer to their index from this common
start. This convention concerns charge rows. A fixed
isometry between **internal** lists, allowed to
use a passive register, can be tensored throughout.
It need not place an internal change at the actual
charge position.

Only rows near the tested rank are used. At fixed
$s,D$ all the physical supports involved in (12)
are much shorter than the distance in labels to
the common start, once $L$ is large. Any exterior
particle to the left keeps its position, and one
to the right is shifted by $2\epsilon$, also if
that particle serves as the common start. An exterior
hop crossing the physical enumeration seam has a
matching hop on the output. The action is the same
on both orders of that hop since the last site
moves by $2\epsilon$ and the first stays fixed.
Moving the common start by a hop also preserves
the local enumeration and every internal index.
Equivalently use the open charge chart of
[PACKETS](../vacancy_excess_20261218/PACKETS.md#test-convention)
and continue the counts outside. All neutral local
relative maps have the ordinary ordered occupation
matrix elements there. In a product of two charged
fields the two exterior CAR signs cancel, using
the sign convention in (9). No fixed global fermion
twist is imposed across the two different counts.

## Truncation with bounded degree sums

At $x=0$ write $J=\Gamma(W)B_0$ as in (9).
The unitary $W$ obeys
$$
 \|(1-E_r)(W-I)\|_1+\|(W-I)(1-E_r)\|_1\le C/r
$$
with $E_r$ the projection to positions $|i|\le r$
and trace norm on one-particle space. This follows
from the [two-sided tail estimate](ISOMETRY.md)
and the missing vectors. Take the polar unitary
$W_r$ of $I+E_r(W-I)E_r$ for $r$ sufficiently large.
It is identity off the interval and differs from
$W$ by $O(1/r)$ in trace norm. Indeed the truncated
matrix is within $O(1/r)$ of a unitary in that
norm, and the inverse square root at its squared
modulus uses a convergent series near identity.
Define $J_{0,r}=\Gamma(W_r)B_0$ and translate.

We call an expansion bounded in degree sums if it
is a sum of products of unit-norm-bounded fields
before and after one bare map, with absolute weight
at degree $d$ summable also after multiplication by
$e^{c d}$ for each fixed $c>0$. Constants may depend
on $c$. Scalar phases and the finite shift of one
bare cut to its neighbour are harmless. In particular
the same bounds hold on writing two nearby bare
choices in common coordinates: their difference is
a finite local change on the two sites on either
side of the cut, or one may simply keep the two
bare choices separate.

The expansion of $K_x$ has uniformly bounded
degree sums. The difference of truncations at radii
$r,2r$ has such sums of size $O_c(1/r)$ with support
within $2r$ of the insertion apart from the bare
map. Indeed the unitary $W_{2r}W_r^*$ is within
$O(1/r)$ of identity in trace norm. Apply the
eigenvector product at the end of (10), dropping
the constant in this difference. The same argument
compares a truncation with the full map or any
larger radius. For these differences the kinetic
commutator between input and output also has
degree sums $O_c(1/r)$. Commuting with a field
applies the bounded one-body hopping and commuting
with the bare map leaves only the finitely many
bonds at the cut. This uses the product rule with
a factor at most $C(1+d)$.

## Rank-summed norms

Write $y=x-D$. For a field product of degree $d$
around the bare insertion or deletion, the cut
rank at $y$ differs by at most $d$ between input
and output since $y$ is on the left. A projection
onto a fixed output rank at $y$ thus requires at
most $2d+1$ input ranks there. The squared norm
summed over $x$ costs at most $C(1+d)$ on a vector
of (11). Indeed a given input rank occurs at
$1+g_i$ cuts, of bounded expectation. The same
reasoning works for projections within bounded
distance of $y$, or with a selected hop at the
cut. This estimate keeps the square sum over $x$
and precedes any triangle inequality over field
products.

More generally a local relative operator of ordinary
norm $a\le1$ with uniformly bounded degree sums
costs at most
$$
                  C a\sqrt{1+|\log a|}                         \tag{13}
$$
in the rank-summed norm. Truncate at degree
$k=\lceil 2|\log a|\rceil+1$. The truncated norm is
at most $a+C e^{-k}$ and uses only $2k+O(1)$
input ranks. Sum the tails with the preceding
square-root loss. This argument uses the small
ordinary norm of the **sum**, without requiring a
particular expansion to have small absolute weight.

Any fixed local relative formula can be evaluated
in the open chart. In particular (7) can be used
in rank-summed norms as follows. Truncate its
packet series and its middle relative operators
to finite sums and finite supports at fixed $s,D$.
Omitted weight and norm errors can be made arbitrarily
small, with uniformly bounded degree sums, using
the expansions of (8) and norm approximation of
each field. The norms of differences of local
relative maps on an open chart are bounded by
their line Fock norms: extend an input by empty
sites outside the chart, where the ordered bare
map is fixed. Conversely these local norm bounds
are independent of the added spectators by the
ordered signs. Thus (13) applies to the difference
between the finite left side and any such
approximation to the right side, first taking
$L$ large enough for the finite supports.
The ordinary norm error from using radius $R$ on
the left is $O(1/R)$ by the preceding commutator
estimate. Consequently the resulting rank-summed
error is $O(R^{-1}\sqrt{1+\log R})=o(s)$ after
the finite approximations are removed. One can
keep both adjacent bare choices in this argument,
since both preserve the count at $y$.

These estimates justify the finite maps (12)
and use of the two identities at an anchored rank.
The next step is to bound their matrix elements
on low-energy incoming vectors.

Codex GPT-6, 2026-12-19. Analytic argument.
No independent review.
