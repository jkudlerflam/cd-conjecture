# Sharp gapped range eight for the eight-state wall chain

## Statement

**[Proved]** Use the [eight-state wall bond](../d8_wall_band_20261204/bond.py)
with $a=4$, fixed $D\ge1$, $0<w\le1$, nonnegative fixed termination
$V$, and
$$
 g=t,\quad \lambda=t^5,\quad U=t^{-30},\quad
 \mu=2\lambda+\nu\lambda^2,\qquad \tau=\lambda^2g^2.
$$
The prices of $P,Q$ are $\mu,\mu+U$. Include an arbitrary fixed real
data field coefficient $u$ and optional oriented data exchange
coefficient $\chi$ at scale $\tau$. Hold all controls fixed as $t$
decreases. For sufficiently small positive $t$ there is a Hermitian,
one-site translation-invariant qubit Hamiltonian of **range eight**
with the following properties for all sufficiently long rings.

* For $L=5N$, each aligned word space carries exactly the whole
  parent $N$-site Hamiltonian. Below a fixed positive energy above
  the absolute ground energy the spectrum is exactly **five copies**
  of the parent spectrum there, with all multiplicities.
* The complement of the sum of the aligned spaces lies at least a
  constant above the bulk energy $eL$. This also holds for the whole
  ring if $5\nmid L$. The constant and the length cutoff are uniform
  for small $t$ at the chosen controls.
* The [fixed-bond lower bound](../qubit_sparse_limits_20261219/WALL.md)
  shows optimality among exact full-space computational word encodings.
  In particular the [fixed-coupling wall selection](../d8_uniform_walls_20261207/README.md)
  transfers for the parent's stated parameters, on qubit rings of
  length five times the compatible parent lengths. All infrared
  assumptions of the parent remain. Five origins are a direct sum,
  with no multiplication of the central charge within a vacuum.

This reduces the previous [gapped range ten](../qubit_range_shrink_20261211/gapper/README.md)
for this family. It uses the same large coefficients as the parent
and introduces no extra adjustable control. Each qubit is physical.
The encoding freezes word positions and uses interactions beyond
nearest neighbours.

## Literal term

Use the [five-bit words](../qubit_sparse_limits_20261219/WALL.md)
with payloads $000,100,010,001,011,101,110,111$ in order
$0,1,A,B,X,Y,P,Q$, followed by the tag 01. Here $X=X_A,Y=X_B$.
Keep the entire off-diagonal eight-bit gate on $x\,01\,y$ for
payloads $x,y$, and the positive diagonal termination $V$ on the
two pairs $PX,PY$. Use the following new diagonal terms **instead
of** all the other terms of the invariant compiler. The Python
function [make_term](wall.py) returns the full $256$ by $256$ matrix.

At every occurrence of 01, called a pivot, look separately left
and right up to distance five for the nearest other pivot. The
distance is between starts. Give each side half of the price
in this table.

| Distance | Intervening bits | Full price |
|---:|---|---:|
| 2 | none | 2 |
| 3 | one bit $z$ | $2+Dz$ |
| 5 | payload without 01 | onsite price of the indicated $0,1,P,Q$ |
| 4 or no pivot found | any | $U$ |

Also charge one on each six-bit window containing no 01.
Each side uses seven bits and can be independently translated into
the first seven sites of the term. The two looks are **added**, so
a longer joint test is unnecessary.

A legal ordinary or express head creates distances 2 and 3 in one
order or the other, with the bit $z$ indicating express status.
The other sites create distance 5. Thus the diagonal sum restricted
to legal strings is exactly the parent diagonal. The same inert
squares as in the invariant compiler kill all wrongly aligned gates.
In particular the termination never fires at a wrong alignment.
This proves exact invariance. It remains to check the hypotheses of
the [gap criterion](README.md) on arbitrary bit strings.

## Local form estimate

Call gaps 2 and 3 short. For a given pivot either adjacent payload
is a head exactly when the gap on that side is short. In fact a
three-bit payload containing 01 puts the next tag at distance 2
or 3, and these are exactly the four head payloads. A nonhead
payload sees distance 5 or an invalid side (distance 4 or greater
than 5). For an invalid side the literal price is always $U/2$.

We distribute diagonal costs to the gate matrix elements. For each
edge of amplitude $v$, diagonal payments $a_1,a_2\ge0$ at its two
endpoints with $a_1a_2\ge|v|^2$ make the resulting two-state block
positive and dominate the absolute off-diagonal form. Local exterior
bits may be read in this **proof decomposition**, with a bounded
radius independent of $t$. The implemented terms are unchanged.

1. Each of the four wall edges has magnitude $\sqrt{\lambda U}$.
   Pay $U/16$ at the endpoint showing $Q$ and $16\lambda$ at the
   other. Every displayed $Q$ uses a nonhead side with price
   $(U+\mu)/2$ or $U/2$ even on an illegal string. At most four
   such charges can use the same side. The total small payment is
   $O(\lambda)$ per pivot. Charge the optional data exchange by its
   magnitude on each endpoint, also $O(\lambda)$.
2. Pay the magnitude of each conversion and switch at both endpoints
   from its incident short gap. A switch requires $P$ to the left
   and a head to the right. At a pivot surrounded by two short gaps
   neither switch, walk nor conversion is active.
3. Consider a walk exchanging a head and a data bit. If there are
   tags at distances exactly five on **both** sides of its pivot,
   pay its magnitude from the short gap on each endpoint. Otherwise
   pay half its magnitude from the short gap on each endpoint and
   another $3/2$ times its magnitude wherever the nonhead side
   lacks a tag at distance five. That side is invalid. The two
   distance-five tag tests lie outside the rewritten payloads and
   have identical results before and after the walk. Each side is
   the nonhead side at one endpoint. Thus at least one endpoint
   pays twice the magnitude and the other at least half.

Here is the key bound on the total charged to one short gap, including
both pivots. Only a pivot with a nonhead on its **outer** side can
charge it. If there is at most one such pivot the cost is at most
$1+g$. If both outer sides are nonheads, the gap is isolated from
other short gaps. For either pivot the tag at distance five through
the short gap is absent, since that tag would be two or three
positions beyond the other pivot. Every walk therefore pays at
most $1/2$ from this gap. Only the left pivot can use a switch,
and a switch and walk cannot charge the same pivot on the same
input. The total is at most $3/2+2g$. For $g\le1/8$ this leaves
at least $1/4$ of the short-gap price. This weighted allocation
includes the endpoint $w=1$.

For clarity, choose $p_i$ to count one for a short gap starting
at $i$, one for a six-bit test failure starting there, and $U$ for
each invalid or $Q$-bearing nonhead side of pivot $i$ (count each
side at most once). The large payments leave at least $U/8$ per
such side for large $U$, even allowing an extra walk payment of
$3/2$. The termination is nonnegative and bounded by a constant
times the short-gap count. Remaining ordinary nonhead prices and
the small payments are bounded in magnitude by $C\lambda$ per site.

One explicit regrouping is to place the paid two-state blocks at
their pivots, collect each short gap's price minus the charges of
both pivots at its left end and keep the remaining large side costs
at the relevant pivots. Keep the six-bit costs at their starts.
Subtract the small payments at their pivots. This gives
$k_i\ge p_i/8-C\lambda$. Each local diagonal magnitude and each
absolute off-diagonal form is bounded by a constant times nearby
$p_j$ plus $C\lambda$, by the same allocations. Multiplying the
energy units by eight verifies (1) of the criterion with
$\kappa=\lambda$. No estimate here sums a uniform small remainder
over the whole ring when pricing a single defect.

## Low words and low spectrum

Use $0,1,P$ as low words. In a long stretch with $p_i=0$, the
six-bit tests force frequent pivots. Adjacent pivots in the
interior have distance exactly five and their intervening payloads
are low. This determines the unique phase there. Conversely every
concatenation of low words has zero costs. Trimming fixed buffers,
for example $B=160$ in the criterion, suffices. This proves its
remaining hypothesis and hence the asserted gap.

If two different phases work around an entire ring, both sets of
mandatory tags occur every five positions. Their relative offset
must be two or three. Every decoded letter then has another tag in
its payload, so every letter is a head. These strings are isolated
diagonal eigenvectors with energy at least $4N$, far above the
claimed low spectrum. The aligned projections commute with one
another (they are diagonal) and with $H$. Consequently their low
spectral subspaces are orthogonal and the multiplicity is exactly
five times the parent's there. This argument makes no claim of
five disjoint copies at the high energies where the codes overlap.

## Checks

Run `python3 wall.py` here with NumPy. The replay takes under a
second locally. It checks both side readings, all 192 short-gap
neighbourhoods and 128 walk and exterior-tag combinations, using
the literal parent for edge charges. At $w=1$, $D=16$, $g=1/16$,
$U=128$, $\lambda=1/8$ it also checks the full physical action on
all 512 encoded inputs of a 15-qubit ring with chirality, field and
termination. The maximum absolute error was zero. These diagnostic
couplings test the operator identities. The small-$t$ theorem uses
the size-independent inequalities above. Codex GPT-6, 2026-12-19,
no independent review.
