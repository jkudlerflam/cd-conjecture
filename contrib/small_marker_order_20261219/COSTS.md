# Local positive costs for both range-three chains

**[Proved]** Apply the [two rotations](ROTATIONS.md) to either
the [four-state](../d4_range3_20261219/README.md) or the
[five-state](../d5_range3_20261219/README.md) chain. We verify
the local bounds (1) of the [order theorem](ORDER.md), on the
whole Hilbert space. The energy units are $t^4$, with the reference
$-\kappa t^4$ per site subtracted. Here $\kappa$ is the supporting
slope for the chosen number $n\ge2$ of payload bits. Fix the path
parameters, including $\eta>0$ in the four-state case, in the
ranges of the respective spacing proofs. No rank condition on
the data transfer is needed for this result.

## An exact local split of the spacing energy

Use the endpoints $f(d,l)$ and $F_d=f(d,d)$ of the
[four-state](../d4_range3_20261219/BAND.md) or
[five-state](../d5_range3_20261219/SPACING.md) zero-mixing
two-path problem with left and right payload lengths $d,l$.
Put $\Delta_d=F_{d+1}-F_d$. In the two cases use respectively
$(m,S)=(6,17/4)$ and $(4,2)$ and prices
$$
 \kappa=\tfrac S2(\Delta_{n-1}+\Delta_n),\qquad
 \nu=SF_n-(m+n)\kappa,\qquad
 \sigma=\tfrac S2(\Delta_{n-1}-\Delta_n)>0 .
$$
The cited proofs give strict discrete concavity and monotonicity
of $F$ and increasing differences of $f$ in its two arguments.
For five states the last property follows immediately by integrating
the product of the two nonnegative heat-kernel increments.

Set $u(0)=0$ and $u(j+1)-u(j)=f(j+1,j)-f(j,j)$. Increasing
differences give
$$
                f(a,b)-F_b\le u(a)-u(b).                          \tag{1}
$$
Indeed telescope the first argument from $b$ to $a$. For $a>b$
each increment with second argument $b$ is bounded above by
the one on the diagonal. For $a<b$ the direction reverses
before the minus sign. The function $u$ is bounded, since its
nonnegative increments are at most $\Delta_j$.

On **any** configuration mark every occurrence of $0AABB1$ or
$AWA0$, respectively. Two copies of the same marker cannot
overlap, by direct inspection of proper prefix and suffix lengths.
Treat everything outside these intervals as unmarked sites.
Take $R=r+1>n$ and cap the gaps $d_i$ of unmarked sites after
each marker at $b_i=\min(d_i,R)$. This uses only a bounded
neighbourhood even if the next marker is very far away. At
marker $i$ set
$$
 V_i=\nu+\kappa(m+b_i)-S f(b_{i-1},b_i)
                         +S[u(b_{i-1})-u(b_i)] .
$$
Then $V_i\ge\sigma|b_i-n|$, by (1) and the supporting line
inequality for $F$. Give each unmarked site beyond the first
$R$ of its gap the additional cost $\kappa$. With no marker
give every site $\kappa$. The sum is **identically**
$$
                  \kappa L+\sum_i[\nu-S f(b_{i-1},b_i)].         \tag{2}
$$
The added differences cancel on the ring. The rules remain
local in a region seeing no marker by assigning the extra cost
whenever the preceding $R$ sites and the current site are all
unmarked.

Define $J_j$ to count a short gap $d_i<n$ at its marker start,
or a site beyond the first $n$ unmarked sites in any gap at the
site itself. In the absence of markers every site counts.
Thus the $J_j$ use a radius depending only on $m,n$ and count
$\sum_i|d_i-n|$ when markers occur, except that a short gap
counts once regardless of its shortfall. Allocate a fixed
$c\le\min(\kappa,\sigma)/2$ from each $V_i$ to the corresponding
$J$'s through the cap, and from each extra $\kappa$ beyond it.
Keep the nonnegative remainder. These redistributions have
radius $O(r+m+n)$ and polynomial size. Whenever the remainder
at a marker is nonzero, some nearby $J$ is nonzero, since the
correct incoming and outgoing gaps give $V_i=0$. The extra site
payments beyond the cap also have nonzero $J$.

## The scalar in the rotated Hamiltonian

On a locally neutral input (5) of [the rotations](ROTATIONS.md)
at $g=0$ has main term $-S f(b_{i-1},b_i)$ times the identity,
up to $P(r)q^r$ per marker, $q=4/5$. In detail, first replace
both lengths by the capped ones in the truncated polynomial
$G_{i,r}$. No walk of $r$ steps sees the change, including any
far-end potentials. The signed hops on each leg preserve the
ordered bits and their signs cancel on return, so the endpoint
matrix element is scalar. Sum the squared source coefficients
over the orthogonal records and use the geometric tail (2)
of the rotation proof to pass to the full inverse on the capped
paths. This reasoning covers a marker with no other one in
range. With no marker in range there is no source term.

Restoring $g$ changes the returned local matrix by at most
$P(r)g^2$ in absolute row and column norm. One species switch
does not return to the recorded input species, so the linear
term vanishes. The second derivative of the series is bounded
by the convergent geometric series with an additional quadratic
factor in the step count, using the uniform bound (2) there.
On a fixed neighbourhood the beta term costs $O(g^4)$ before
the $t^4$ factor. The marker counterterm is exactly $\nu$ per
neutral marker. In particular, after adding $\kappa t^4 L$,
the neutral part may use $t^4$ times (2) on every configuration,
with local errors as described next. Extending this scalar
to nonneutral neighbourhoods only adds bounded coefficients
times $t^4$ there.

## Accounting for all other entries

Work first in unscaled energy units. Let $Z_j$ be the original
nonnegative local high-energy costs, and $M_j$ the medium
defects of the rotation proof. There are fixed nonnegative
integer indicator definitions for $M_j$, also outside admissibility.
We spell out the local form bookkeeping to avoid treating a
global $O(L)$ error as the cost of one defect.

For every Hermitian off-diagonal transition between two basis
words, diagonal payments $a,b$ at its two ends with
$ab\ge |v|^2$ make that block positive and bound its absolute
off-diagonal form. These payments are local. More explicitly
a matrix with row and column bounds $\rho$ from a designated
high endpoint to other words may use $B|v|/\rho$ on that
endpoint and $\rho|v|/B$ opposite. The total payments there
are bounded by $B$ and $\rho^2/B$, respectively. Zero matrices
need no allocation. The same rule with equal payments $|v|$
works for entries having resources at both ends. A negative
diagonal can be paid directly.

Group terms by their local centers, as in the rotation proof.
There are only polynomially many centers or blocks able to
charge a given site. In using a nearby defect one may pick
the first in the lifted support in a fixed order, with a separate
choice at each endpoint. Splitting by this choice uses local
diagonal tests, and row bounds apply to the entire chosen
class. In what follows take a polynomial $B_r\ge1$ larger
than all the support incidence bounds, multiplied by fixed
constants sufficient to reserve half of each positive margin.
Different occurrences of $P(r)$ can absorb this polynomial.

* Large discarded entries with a high defect on both sides
  are at most $P(r)t^{-6}$ or $P(r)t^{-3}$ per center. Pay
  them from $Z_j$ at those sites. The minimal nonzero $Z_j$
  is at least $t^{-7}$ or $t^{-8}$ respectively. Other high
  entries, including any discrepancies in local extensions,
  have norm $P(r)$ and at least one high endpoint. Use the
  preceding unequal payment with $B=t^{-7}/B_r$ or
  $t^{-8}/B_r$. This leaves at most $P(r)t^7$ per center
  to subtract on the other endpoints. A polynomial number
  of the large two-sided payments uses only a vanishing
  fraction of $Z_j$ as well.
* For the admissible kinetic operator $K(g)$ give each
  allowed walk, read and turn its absolute payment on each
  end, using the incident mobile or active sites. The diagonal
  leaves at least $1/2$ per medium defect by the explicit
  local margins of the rotation proof. This statement is
  local. The two contact diagrams per long marker in the
  four-state model have their changes assigned to the disturbing
  defect. In the five-state model the subtractions from
  $3N_C$ cancel exactly at tags and forced guards and the
  remaining endpoint prices are nonnegative. If a failed
  high test interrupts these assignments, the loss involves
  only the bounded number of rules next to that test and
  is paid from $Z_j$. Positive residual kinetic costs
  vanish in locally neutral regions.
* Corrections between two endpoints each with a nearby medium
  defect cost at most $P(r)t$ per center after this kinetic
  accounting. Pay both sides from the remaining medium margin.
  For a neutral endpoint opposite an active one use
  $B=1/B_r$ on the active side. Equation (6) of the rotation
  proof then costs at most $P(r)(t^4 q^{2r}+t^6)$ on the other
  side. The classification is by a common enlarged local
  window. If neither endpoint has a high defect, and at
  least one has no medium defect, that endpoint has the
  neutral completion used in the calculation. An excitation
  present at only one end must be within the local change.
* On neutral-to-neutral entries, retain the scalar (2) and
  pay the local absolute errors above. The unconditional
  $P(r)t^5$ circuit errors can also be paid by their absolute
  row sums at each center.

Each of these payments is an equality of bookkeeping for the
operator. Keep the off-diagonal block with its two payments
at its anchor, subtract the charged amounts at the funding
sites, and keep any resulting positive diagonal balances.
Payments exceeding what is assigned at a site in the small-error
categories are retained with a negative sign, bounded by the
stated local error. Equivalently, one can add and subtract
the full local row-payment functions. A finite redistribution
between centers preserves the sum exactly, including on strings
with multiple neighbouring faults. The enlarged supports,
the number of incident anchors, and the local matrix bounds
grow at most polynomially in $r$.

After dividing by $t^4$ this gives the two bounds (1) of
[the order theorem](ORDER.md) with
$$
 p_j=t^{-4}(Z_j+M_j)+J_j,\qquad
 \epsilon=P(r)(t+g^2+q^r),\qquad M=P(r).                         \tag{3}
$$
For the upper absolute bound, each paid block is bounded on
nonnegative vectors by twice its diagonal payments. High
balances are bounded by neighbouring $Z_j$, medium balances by
nearby $M_j$ or $Z_j$, and the spacing balances by nearby $J_j$
times polynomial constants, as shown after (2). The remaining
absolute forms have the displayed small bound. The lower-bound
coefficient $c_*$ can be fixed positive independently of $r$,
since the high and medium margins each retain a fixed fraction,
and $c$ in the spacing assignment is fixed by $n$ and the path
parameters.

On either model, zero costs on a long interval first enforce
admissibility, then neutral tiles, and finally exactly $n$
bits between markers in the interior. All tests in $p_j$
itself have fixed radius depending only on the fixed target.
In particular any wrong window of the W indicator in five
states forces a cost in a fixed neighbourhood independent of
$r$. This verifies the remaining local hypotheses.

## Choices of cutoff and provenance

Take $z=t+g^2$ and
$r=\max(n+1,\lceil\log(1/z)/\log(5/4)\rceil)$.
Then $q^r\le z$ and every polynomial loss in (3) or in
the order theorem is at most a fixed power of $1+|\log z|$.
The same choice applies to fixed small $g$ as $t$ decreases.
No inverse system-size gap appears. Analytic proof by Codex
GPT-6, 2026-12-19. No independent review.
