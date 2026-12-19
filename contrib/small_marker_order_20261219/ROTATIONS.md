# Two local rotations on the physical rings

This note uses the literal [four-state](../d4_range3_20261219/README.md)
and [five-state](../d5_range3_20261219/README.md) range-three chains.
The marker index denotes the start of $0AABB1$ or $AWA0$ respectively,
so a neutral tile has length $m=6$ or 4. Single data bits are also
neutral tiles. Use the actual couplings of each model. Take
$0\le g\le1/12$, $0<\eta\le1/16$ in the four-state case, and keep
the finite price and all path controls bounded independently of
$t$ and the ring length. Constants may depend on these controls.

**[Proved]** We give an exact local change of frame on the entire
physical space. Write $r\ge1$ for a walk cutoff, at most a fixed
constant times $1+|\log t|$, and take the ring larger than a
sufficiently large polynomial in $r$. Use $P(r)$ for polynomial
bounds, changing from line to line. The two rotations have radius
at most $P(r)$ and change any fixed local observable of norm one
by at most $P(r)t^2$ in operator norm. They preserve every W
position in the five-state model.

The leading action **between locally neutral configurations** in
the resulting frame is $t^4$ times the recorded two-head return
plus the marker price and beta term in the original finite-ring
proofs. Use the inverse series below through $r$ steps. The
remaining error in this action has absolute row and column sums
at most $P(r)t^4(t+q^r)$ per center, with $q=4/5$.
We will also track entries leaving neutrality and their local
energy charges. This is essential for comparing the bulk with
a small number of faults. No fixed-length remainder of size
$O_L(t^5)$ is used in this argument.

## Conventions on local entries

A local matrix bound in this note refers to the larger of its
maximum absolute row sum and maximum absolute column sum. These
bounds multiply under products and do not change on tensoring
by identities. Projecting out entries by classical input and
output tests cannot increase them. For off-diagonal entries one
can regroup all contributions by the leftmost changed site of
their short support, using a lifted interval on the ring. All
terms contributing to this assignment lie within twice the
previous radius of that site. This costs only a polynomial for
polynomial radii and bounded multiplicities of centers. The adjoint
has the same anchor. This convention in particular combines the
two spectator terms of the four-state walk **before** estimating
its amplitude.

A locally clean interval means that the indicated zero-cost tests
hold there, including a buffer outside the entries being computed.
Tests of global admissibility on such entries can be implemented
by local tests. For four states the maximal two-or-more-carrier
runs are $BA$ or $AABB$, and the latter has guards $0,1$.
Thus after trimming a fixed buffer one can cut outside runs
and guards and continue by data bits. For five states the W's
are at least three apart. Each has a tag and at most two forced
guards. One can retain the W's in the interior and their required
neighbours, drop other W's, and continue by data, keeping forced
guards when needed. Shared guard constraints among the retained
W's already hold. For the smaller neutral languages the same
property follows by keeping whole neutral tiles. In all cases
the retained interval can be embedded in an arbitrarily long
ring and additional distant markers can be installed. Consequently
an identity of local transitions on admissible or neutral inputs
can be checked by such completions, with a fixed increase of the
buffer for each fixed-size operation. Diagonal cancellations
below are assigned to individual sources or markers.

For an anti-Hermitian sum $S=\sum S_i$ of local generators we
implement its rotation by a symmetric product. Colour the centers
so supports of the same colour are disjoint, apply half the
generators in colour order and then half in reverse order,
exponentiating each. Here the action on operators is conjugation
with sign chosen to give $[S,H]$ at first order. This realizes
the first two commutators $[S,H]$ and $[S,[S,H]]/2$ exactly as
Taylor coefficients. For example the quadratic term follows
by pairing the two orderings, or by reversibility of the symmetric
product.

If the generator radius is $O(r)$, use $O(r)$ colours. The cone
of one initial term has radius $O((1+r)^2)$, with only polynomially
many conjugations. For each of them the absolute matrix norm above
bounds a commutator by twice the product. Thus if all generator
norms are at most $\sigma$, the tail after degree two is bounded by
$P(r)\sigma^3 e^{P(r)\sigma}$ times the input norm. This follows by
multiplying the scalar exponential majorants in the cone, and
applies as well at lower truncation orders. Proper colourings
can be extended or changed across cuts as in [the order
criterion](ORDER.md). The Hamiltonian in each frame is the exact
conjugate, with the Taylor tails retained as local matrices.

## High penalties

Let $Z=t^{-12}D+t^{-7}Q$ for four states, $Z=t^{-8}Q$ for five.
Write $Q=0$ for admissibility, $P$ for its projector. The local
summands of $D,Q$ are nonnegative and vanish on admissible inputs.
The large transitions are
$$
 B=\sqrt{2\eta}\,t^{-6}U+t^{-5}V
 \quad\text{or}\quad B=t^{-3}V
$$
in the two respective notations. From an admissible neighbourhood
these always enter a forbidden one. For four states they enter
$D>0$, as verified in the [weighted grammar](../d4_range3_20261219/REDUCTION.md).
For five states the relay creates a B tag.

Let $B_{\rm out}$ retain, for each transition, both orientations
of precisely those edges with a clean endpoint in a fixed
neighbourhood covering all affected tests and the preceding
grammar buffer. The discarded large entries have a high defect
nearby at **both** endpoints. Use the anti-Hermitian generator
with entries
$$
 (S_1)_{yx}=(B_{\rm out})_{yx}/(Z_y-Z_x).
$$
Only changed tests enter the denominator. It has magnitude at
least $t^{-12}$ or $t^{-8}$ respectively, so the generator is
local with norm $O(t^6)$ or $O(t^5)$ at each center. The first
commutator with $Z$ cancels $B_{\rm out}$.

After the first circuit the terms to keep besides $Z$, the
discarded large edges and the original bounded part are
$$
             [S_1,B-B_{\rm out}]+\tfrac12[S_1,B_{\rm out}].
$$
They have bounded local norms. The remaining errors are $O(t^5)$
locally. In fact for four states the third-order cone estimate
on $Z$ gives $O(t^{18-12})$, the second on $B$ gives
$O(t^{12-6})$, and the first on the bounded part gives $O(t^6)$.
For five states the respective powers are $7,7,5$.
On locally admissible endpoints the first displayed commutator
contributes zero, and the second gives the usual negative return
$-P B Z^{-1} B P$. For four states replace the inverse between
these endpoints by $t^{12}D^{-1}$ at a local error $O(t^5)$
after including both large terms. Only boundedly many tests
can be changed and $D\ge1$ there. This calculation is local
because only overlapping operations can remove the newly created
violation.

Thus the bounded admissible part, before the second rotation, is
$$
 K(g)+t C_1+t^2 C_2+t^4(\nu N+g^4 E_\beta).                       \tag{1}
$$
Here $N$ counts neutral-length markers on the neutral space.
In four states use $K_*,C_1,C_2,m$ of
[the reduction](../d4_range3_20261219/REDUCTION.md) for
$K(g),C_1,C_2,N$. In five states use $PKP,0,C_*,N_W$ of
[the tag calculation](../d5_range3_20261219/README.md).
Extend the bounded entries locally by keeping them where both
endpoints satisfy the nearby high tests. All discrepancies
outside this prescription have at least one locally high
endpoint and bounded matrix norm, apart from the discarded
large edges already identified. For example, an original bounded
move into a high state need not be rotated away at this step.

## Active configurations and the inverse with a finite walk cutoff

Inside admissibility let $P_0$ be neutrality. A medium defect is
an isolated carrier or a short $BA$ marker for four states, and
a mobile head or an active tag for five. Use the local definitions
in the two original constructions. In particular a five-state C
at a tag or a forced left guard is excluded from the mobile count.
Write $M_j$ for the sum of these indicator tests at position $j$.
Off admissibility we use the same nonnegative indicator rules.
A clean window for both the high and medium costs is neutral
after trimming a constant buffer.

Here are the local identities from the reductions that we use.

* $K(g)$ preserves neutrality and annihilates it. On admissible
  words its diagonal minus the absolute sum of outgoing transitions
  pays at least $1/2$ per medium defect. For four states the
  walk and read charges are at most $2+3g$ per mobile head.
  The contact diagonal is the sum of the two returns at each
  long marker and $3\eta$ there. It cancels unless a neighbouring
  short marker or head disturbs its denominators. The total
  possible loss can be charged by $4\eta$ per such neighbour.
  Thus the two margins are $1-3g-4\eta$ and $2-4\eta$.
  For five states the margins are $1-3g$ per mobile and 2
  per active tag, with additional nonnegative endpoint costs.
  These are local assignments of payments. Near a failed high
  test the same bookkeeping can leave a bounded local loss
  charged to that test.
* $C_1P_0=0$. Write $C_2P_0=\sum_i Y_i P_0$.
  For four states $Y_i$ replaces $0AABB1$ by
  $s_d\,d\,BA\,e\,s_e$ with amplitude $-w_{de}$ as in
  [equation (2)](../d4_range3_20261219/REDUCTION.md). For five
  it replaces $AWA0$ by $BW0B$ or $AW1A$ with amplitude $-1$.
  These rules include the exact diagonal cancellations at each
  initial marker. In both models the output has a single active
  marker and two mobile heads. The four-state mixed-return
  enumeration uses [all neutral local contexts](../d4_range3_20261219/contexts.py).
* For a source $i$ surrounded by other neutral markers, $K(g)$
  on its propagated sector is the active operator $K_i(g)$
  of the two tapes. The short marker or active tag, including
  its record, stays at $i$ (up to the fixed offset in the tile).
  There is one head on each neighbouring tape. Each has at most
  two walks and three changes of species of amplitude at most
  $g$. The diagonal lies between $8-2\eta$ and $8+2\eta$ for
  four states, and between 8 and 10 for five. These estimates
  include both empty tapes. In particular
  $$
                    B_i=I-K_i(g)/12,\qquad
                    \|B_i\|_{\rm abs}\le q=4/5.                   \tag{2}
  $$
  Here and below the norm is the absolute row and column norm.
  The constant 12 exceeds every diagonal, and the absolute
  off-diagonal sum is at most $4+6g$. Orthogonality of active
  markers is literal in the configuration basis.

Use the truncated inverse and local source
$$
       G_{i,r}={1\over12}\sum_{k=0}^r B_i^k,\qquad
       A_i=G_{i,r}Y_i.                                             \tag{3}
$$
To define $A_i$ as a local matrix, require the full source and
a neutral surrounding interval of radius $r+C$ on the input.
One can fix $C$ larger than all the source, guard and local
cost radii combined, leaving a few unchanged exterior sites.
Compute up to $r$ steps, reading only the reached tapes and their
boundary tests. Require all affected high tests zero on both
endpoints. Keep every other site unchanged. An input without
such a source gives zero. These conditions keep every required
neutral column. They also ensure $A_i$ commutes with **each**
local high cost $D_j,Q_j$, since the changed region has only
zero high tests before and after. For five states it preserves
all W positions.

For precision about row norms of the local construction, one
may group the neutral inputs by the two nearest other marker
locations, each capped just beyond the walk and its buffer.
For a capped side complete that tape by enough data and a fresh
marker beyond reach. Outer untouched bits that test neutrality
are spectators. In each group (3) is a restriction of the matrix
on the two completed tapes, over **all** payloads, with diagonal
input tests. No sum over the exponentially many internal words
is needed in the bound. Equation (2) controls both directions
of the walk on that matrix. The source has bounded row and
column sums. There are at most $O((r+1)^2)$ groups, so all the
local norms are at most $P(r)$. This also justifies the local
use of (2) on a long ring with a single marker. A path of at
most $r+1$ steps on that ring cannot see the two distant
ends meet. The same discussion applies to (3) followed by
one additional step.

## Second circuit

Use $S_2=t^2(A-A^\dagger)$ with $A=\sum_i A_i$. The symmetric
product has polynomial radius, with tails on bounded terms after
degree two bounded by $P(r)t^6$. It commutes exactly with $Z$.
All errors from the first rotation keep the indicated bounds up
to polynomial factors. In particular a requirement of a failed
high test near one endpoint survives conjugation on that endpoint
because every individual high test is preserved. The cone only
enlarges the support polynomially. The two observable estimates
now follow from the linear cone bounds on the two circuits.

Write $S=A-A^\dagger$. Up to local errors $P(r)t^5$ in (1)
the resulting bounded part is
$$
 \begin{split}
 K(g)+t C_1
 &+t^2(C_2+[S,K(g)])+t^3[S,C_1]\\
 &+t^4\left(\nu N+g^4E_\beta+[S,C_2]
                +\tfrac12[S,[S,K(g)]]\right).                  \tag{4}
 \end{split}
$$
Check its entries on locally neutral inputs. On such columns
$A^\dagger$ vanishes, and the order-$t^2$ term is the sum of
$Y_i-K_i(g)A_i=B_i^{r+1}Y_i$. Its local norms are bounded by
$P(r)q^r$ using (2), after regrouping by changed sites if needed.
At order $t^3$ the neutral compression vanishes because $C_1$
kills neutrality in either direction. The open entries of this
order cost at most $P(r)t^3$ locally.

In the neutral compression the two commutators at order four give
one term per source,
$$
     -A_i^\dagger Y_i-Y_i^\dagger A_i+
               A_i^\dagger K_i(g)A_i
          = -Y_i^\dagger G_{i,r}Y_i
             -Y_i^\dagger G_{i,r} B_i^{r+1}Y_i .                  \tag{5}
$$
A neutral sink must be at the same active marker. Products with
two different source centers vanish in this compression even
when their supports overlap. The last term has local norm
$P(r)q^r$. These identities for locally neutral inputs hold
inside a polynomial buffer by the completion argument. For
the diagonal one may assign the two returns in $[S,C_2]$ to
the generator center and the double commutator to its outer
generator center. For a neutral input the diagonal contributions
with $K(g)$ acting directly on the input or output vanish after
summing the affected $K(g)$ terms, since its local diagonal
cancels per marker and its moves require a mobile head. Thus
(5) is an identity at individual centers, without assuming that
a difference between two extensive diagonal sums is a small
local matrix.

In particular the only remaining off-diagonal entries from a
neutral input to a nonneutral admissible output have local row
and column bounds
$$
                        P(r)(t^2 q^r+t^3).                       \tag{6}
$$
These bounds concern the bounded part, with the $P(r)t^5$
errors kept separately. Terms initially supported at high
violations keep their own classification. Among admissible
entries with medium defects on both sides, the changes to
$K(g)$ cost at most $P(r)t$ locally. The local payment
argument using these estimates is given separately.

## Verification

The circuit identities use actual conjugations on the physical
space. The polynomial bounds only use the reached intervals,
absolute matrix norms and finite-order expansion of a local
circuit. The two-tape constants follow directly from the
literal head rules. Codex GPT-6, 2026-12-19. No independent review.
