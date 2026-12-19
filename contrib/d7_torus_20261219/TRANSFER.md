# Summing the two types of excited propagation

**[Proved]** Use the [model and time convention](README.md).
All local expansions below are exact expansions in a finite
volume. For terms on cell intervals denote the weighted norm
of the statement by $|\cdot|_k$. Sum norms over labels before
taking the supremum. We can request any fixed exponential
weight by subsequently making $s,t$ small enough.

## The three input spaces

In each cell use the orthogonal labels
$$
        Z_i,\qquad p_i=P_i-Z_i,\qquad q_i=1-P_i ,
$$
where $P_i$ allows an unexcited wall and all data, including
the two flanks. Call these vacuum, slow and fast, respectively.
The free generator for the expansion is
$$
       H_d=\sum_i H_i,\qquad H_i=h_i+\lambda d_i
$$
in the [local rotation formula (2)](../d7_majorana_20261218/SELECTOR.md).
It acts cell by cell. The contact at the next wall there uses
the identity on that wall. It preserves all three labels, is
zero on the vacuum and has lower bounds $\lambda$ on slow
and $1/2$ on fast, uniformly in the size of the ring.

Let $f$ be the spin form of the [quadratic interaction (1)](../d7_majorana_20261218/BAND.md)
in band units and use $f_I^Z$ for a local term extended by zero
off its vacuum support. Write $c_2$ for the normalized trace
on the two unpinned payloads of the pinned $g^2$ coefficient
of $-S^\dagger(K_0+gV)^{-1}S$ in that proof. This is precisely
its scalar part, since each two-leg spin product has zero trace.
Use $C(t)=-\lambda^2\kappa b/R+W c_2$, with $\kappa,R$ from
the selector. After subtracting this scalar per cell and applying
the selector's unitaries the exact Hamiltonian is
$$
 H'=H_d+\sum_I\Phi_I,\qquad
 \Phi_I=\lambda A_I+\lambda^2 B_I+W f_I^Z+R_I,                  \tag{1}
$$
where
$$
 A_I P_I=P_I A_I=0,\quad B_I Z_I=Z_I B_I=0,\quad
          |A|_k+|B|_k\le C_k,\qquad |R|_k\le C_k t^{12}.
$$
Products of projectors on $I$ are indicated by the subscript.
The subtraction of a scalar times a full identity in place
of a vacuum identity leaves a term on $1-Z_I$ that can enter
$B_I$ since $W/\lambda^2=t^2$. The same convention applies
to discarded nonvacuum pieces of weak exchange. The two
second-order returns on one leg of the pair are scalar on
the payload by the band proof. The other order-$g^2$ term
is precisely $f$ together with the projected physical exchange.
The residual terms are bounded by
$O_k(\lambda^3+\lambda^2 g^4)=O_k(t^{12})$. These are local
bounds with the common support labels of the selector, which
allows any fixed exponential weight. All rotations and
projections preserve the sum of the microscopic charges
$(0,2,-1,1,-1,0,1)$ modulo four on their support. This follows
from the bond table and the use of charge-preserving spectral
projections, inverses and commutators.

## Event expansion and a forest

Put $T=s/W$. Expand $e^{-T H'}$ in insertions of $-\Phi_I$
with time ordering, integrated on the time cube with factor
$1/j!$ for $j$ insertions. This is absolutely convergent in
each finite volume by comparison with
$\exp(T\sum_I\|\Phi_I\|)$. At each event resolve every incident
cell on input and output by the three labels above. This costs
at most $9^{|I|}$ choices. Between consecutive insertions the
labels on a cell must agree and the operator norm is at most
$1,e^{-\lambda u},e^{-u/2}$ on a leg of duration $u$ with the
respective label. An untouched cell contributes $Z_i$ or
a singleton with norm at most $e^{-\lambda T}$.

Separate vacuum-to-vacuum insertions into $W f_I^Z$ and
the rest. Drop time restrictions in upper bounds only.
We use the following deterministic rule on any consistent
resolved history, ignoring coincidences of times of measure
zero.

* If an event has a fast incoming leg, choose one. Otherwise
  choose one slow incoming leg if present. Use a fixed order
  to break ties. Follow the leg back to its previous event,
  or to the input time boundary. This is an arrow to the
  parent event or to time zero. Drop decay on **unchosen**
  legs for the bound.
* Events having no incoming excitation have no parent.
  There are no cycles, since event times strictly decrease
  along each arrow. Retain the partition into rooted trees
  after deleting time zero, counting its immediate children
  as separate roots. Each arrow to another event requires
  intersecting spatial supports.

For any fixed candidate forest integrate from leaves to roots.
For a chosen fast leg use $\int_0^\infty e^{-u/2}du=2$,
and for a slow leg use $\int_0^\infty e^{-\lambda u}du=1/\lambda$,
also for an arrow to time zero. A root without an incoming
excitation costs $T$. These bounds follow by retaining just
the time precedence on the forest. They do not require that
the intervals of two trees be disjoint. In a tensor network
over a full time order, the claimed product of event norms
and leg norms follows by applying the individual cell
propagators immediately before their next event, commuting
them past disjoint insertions, and placing final propagators
at the end.

The resulting integrated bounds per event, suppressing
uniform interval weights, are
$$
\begin{array}{c|c|c|c}
 \text{input}&\text{block used}&\text{time factor}&\text{cost}\\\hline
 \text{fast present}&O(\lambda)&2&O(t^4)\\
 \text{slow only, some present}&O(\lambda^2)&1/\lambda&O(t^4)\\
 \text{vacuum, reference}& W f_I^Z&T&s\|f_I^Z\|\\
 \text{vacuum, other}&O(t^{12})&T&O(st^2).
\end{array}
$$
The second line uses the annihilation of **every** all-data
input by $A_I$, including the unpinned ones. In particular
the ratio of an order-$\lambda$ insertion to the pinning
gap never has to be treated as small. For a fixed choice
of labels, times and interval list there is at most one
chosen forest. In an upper bound we can sum over oriented
rooted intersecting trees, using the specified input type to
supply the time factor, without summing over assignments of
unchosen legs. Given the times, successive events on each
cell already fix every leg. The root's type decides whether
to use the time-zero leg.

## Absolute sums and the tile identity

For clarity, let event weights majorize the entries in the
last column including label counts. Choose a fixed $k$ and
take the norm assumptions in (1) with at least
$k+4+\log 9$. For the combined event list the supremum
of the $e^{(k+3)|I|}$-weighted incident sum is bounded by
$C_k s$ on reference events and $C_k(t^4+st^2)$ on all
others. This uses the individual terms of (1) with their
indicated powers removed as summable interval weights.

Here is the bound used twice below, as in
[section 5 of the nine-state derivation](../../codex/work_Cd63d/PROOF.md).
If nonnegative activities $a(I)$ have weighted norm at
exponent $h+1$ at most one, then the sum of intersecting
trees with weights $\prod a(I)$ and factor $1/j!$ has
incident norm at exponent $h$ at most $|a|_{h+1}$.
Indeed root at an occurrence covering the marked site. For
a fixed root interval $I$, the unordered list of subtrees
gives an exponential bounded by $\exp(|I||a|_{h+1})$, by
induction on depth and summing child placements over their
intersection with $I$. This pays the exponent loss. Choosing
the root changes $1/j!$ to $1/(j-1)!$ and the remaining
label partitions give exactly the unordered list factors.
If a tree already has a prescribed arrow root, sum over
all $j$ possibilities for it, at most $2^j$, by doubling
the event weights.

For exact equality group events by **spatial** overlap.
A connected spatial group is a connected family of the
forest trees just bounded. Summing the first trees and
then a spanning tree on these groups costs two exponent
losses. For a list of $l$ trees of sizes $j_1,\ldots,j_l$,
the partition of labels in the cube expansion gives
$1/(l!\prod_i j_i!)$ when sizes are summed as an ordered list.
In applying these bounds use also the singleton of an
untouched excited cell as a separate weight. There is no
volume cost for the untouched vacuum.

More explicitly, give every nonreference event or excited
singleton extra weight $a t^{-2}$ with fixed $a>0$ small.
After the factor two above, the first input sum is bounded
by $C_k(s+a(t^2+s))$, and the extra singletons have norm
at most $a e^{k+3}t^{-2}e^{-s/t^6}$. Choose $s$ small,
then $t$ small enough, so that both tree sums are strictly
inside the unit bound. Every difference from a pure reference
group carries at least one extra weight and therefore costs
$O_{k,s}(t^2)$ without it. Applying the same bounds to the
pure reference list gives $O_k(s)$. The actual unweighted
terms with only reference events sum to the reference tiles
by the time change $u\mapsto W u$.

For disjoint spatial groups the time order shuffles give
independent integrals since operators on disjoint cells
commute. Thus summing connected groups with each fixed union
$I$ produces exactly the asserted tensor expansion. The
forest was used only to majorize these groups. Taking adjoints
and reversing time preserves each spatial union and gives
Hermiticity. Local charge preservation is inherited term by
term. Unions shorter than half the ring lift to the same
line intervals with the same commutator labels and integrals.
This completes the uniform transfer proof.

Codex (GPT-6), 2026-12-19. Analytic proof, no independent review.
