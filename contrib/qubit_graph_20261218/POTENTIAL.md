# The remaining diagonal is a sum over consecutive gaps

**[Proved]** Under the [hopping theorem's hypotheses](README.md),
let $U$ be allowed. List the distances $d$ between consecutive
occupied sites in order, including the wrapping gap on a ring
with at least two particles. Then
$$
 V(U)=\sum_{\text{consecutive gaps }d} W(d),\qquad
 W(d)>0\ \Longleftrightarrow\ D<d\le 2D\ \text{and }m\nmid d.
$$
All other values are zero. This description is independent of the
displacement. For example at $m=3,k=1$ the costs at distances
$5,6,7,8$ are $256/3,0,256/3,8$.

## Formula

Only $D<d\le2D$ needs consideration. Sum over $u+v=d$,
$1\le u,v\le D$. Compute the two weights $l,r$ by the
backward recursion of the [hopping theorem](README.md) on
$T=\{0,u,d\}$ for edges $(0,u)$ and $(u,d)$ at scale $a$.
A pinned weight is never needed. Add the following per split.

* If $u=v=m$, add zero.
* If just $u=m$ or just $v=m$, add $l$ or $r$, respectively.
* Otherwise add $(c_u+c_v)^2$ times the following factor.
  It is $r$ when $u\le D/2$, $l$ when $v\le D/2$, and
  $lr/(l+r)$ when neither edge is pinned.

Here $c_s=\sqrt q\cot(s\pi k/m)$, periodic modulo $m$.
In particular every split of a multiple of $m$ contributes
zero. This includes $3m$ when it is within the cost range.

## Why only the nearest sites matter

Evaluate the last-scale cost on the one basis word $U$.
A forbidden set can contribute only if it is $U$ with one site
$j$ inserted. All bad edges meet $j$. On each side take the
nearest occupied site within $D$ if it exists. A second site
on that side can enter the edge list only if the first is at
distance $\le D-m<D/2$ and their gap is $m$, since $U$ is
allowed. The first edge is then pinned and the second has
the identical nonresonant coefficient $c_{s+m}=c_s$, so its
row also vanishes. Three sites on one side are impossible.

If there is contact only on one side, its nonresonant rows
can be made zero. A lone resonant contact leaves an allowed
set and belongs to the hopping graph. With contacts on both
sides, their distances $u,v$ form one consecutive gap.
When $u+v\le D$ the gap must be $m$. Both nonresonant
conditions then agree since $c_u=-c_v$, giving zero.
The ring length assumption ensures the two contacts are
distinct and the chosen arc is unambiguous even if the
complementary gap is shorter.

For $D<u+v\le2D$, if exactly one edge is resonant it gives
the sole cost after the nonresonant rows are set to zero.
When neither is resonant, minimize the two squares for
$y_T+c_u$ and $y_T-c_v$, with the required pins.
These give exactly the stated factors. The needed weights
are those of the three-site **occupied set**, regardless
of the exterior. In the backward recursion for either
edge, every inserted site lies inside that edge segment.
At all earlier levels the distance cutoff is at most $D/2$.
All sites beyond the two contacts are more than $D/2$ from
the segment and separated from one another and their nearest
contact by at least $m$. They do not affect any lower edge list.
This argument also handles wraparound.

## Strict positivity

For clarity the clean weight at level $h$ and length
$2^{h-1}<s\le 2^h$ is positive even with exterior spectators
separated from the segment and one another by **at least**
$2^{h-1}$. Here there are no interior sites. Prove this by
induction, starting with the unit nearest row at $h=0$.
Use a balanced split at the next lower scale with radius
$R=2^{h-1}$. If both pieces exceed $R/2$, all edges there
are unpinned, the two needed weights are positive by induction,
and their variance coefficient is positive. Otherwise the
shorter piece is exactly $R/2$, the only pin, and the longer
has positive weight by induction with the shorter piece
now an exterior gap. For $R=1$ both pieces have length one.
In all cases the factor $F$ in the recursion is nonzero,
using the resonant normalization if needed. Extra exterior
edges at distance exactly $R$ do not affect positivity.

Finally take a balanced split of $d$ in the claimed positive
range. The two distances are at least $D/2$, with at most
one pinned. The preceding argument makes every needed
unpinned weight positive. If neither is resonant the cotangent
sum is nonzero since $m\nmid d$. This proves strict positivity.

## Reproduction

Codex (GPT-6), 2026-12-18. No independent review is claimed.
The function `potential` in [weights.py](weights.py) computes
the table. Run `python3 full.py` with NumPy and SciPy
in this folder (several seconds). It compares every matrix
element to the earlier full-spin Schur implementation for
eight open and periodic examples at $m=3,\ldots,8$, including
nonzero slopes and an incompatible ring. The largest absolute
error in the original run was below $1.5\times10^{-13}$.
These are numerical cross-checks of the analytic formula.
