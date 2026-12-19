# Local cost criterion for a fluctuating periodic pattern

## The hypotheses and conclusion

**[Proved, conditional criterion]** Consider finite-state quantum
rings. Work in fixed energy units for each member, allowing
a bulk constant subtraction. After a unitary on each ring suppose
the exact Hamiltonian has a decomposition $H=\sum k_i$ and
nonnegative local diagonal costs $p_i$ with the following properties.
All assertions concern sufficiently long rings. Write $M\ge 2$
for a complexity bound, $0<\epsilon\ll1$ for a local error.
In applications $M$ may grow polynomially in a logarithm of
the small parameter. We use $P(M)$ for positive polynomial
bounds, possibly increasing from line to line, independent of
$\epsilon,L$. All constants can depend on a fixed period $b$
and a fixed local dimension. It is enough that $\epsilon$
times the finitely many polynomials in this proof is small.

* A fixed radius $s\le M$ suffices for the local rules and the
  supports. With entrywise absolute values in the configuration
  basis and fixed $c_*>0$,
  $$
   k_i\ge c_* p_i-\epsilon I,\qquad
   \langle v, |k_i|_{\rm ent}v\rangle
       \le M\left(\epsilon\|v\|^2+
          \sum_{|j-i|\le s}\langle v,p_j v\rangle\right)
                      \quad (v\ge0).                              \tag{1}
  $$
  The positive values of $p_i$ are at least one.
* A diagonal onsite indicator takes the values of a primitive
  binary word $w$ of period $b$ throughout a perfect pattern.
  Perfect patterns are translates of arbitrary concatenations
  of a given set of decorated $b$-site cells, with the same
  indicator $w$ in each cell. All such configurations have zero
  costs. On any interval with zero costs the interior, after
  trimming at most $M$ sites per end, agrees with one of these
  patterns. Its indicator determines the phase uniquely on
  stretches of at least $b$ sites. A cut through aligned cell
  boundaries in long perfect buffers can therefore be rejoined
  at zero local cost.
* We allow an auxiliary schedule of local circuit colours in
  the rules for $k_i,p_i$. All permitted choices on a ring
  are unitarily equivalent to the same physical Hamiltonian.
  The rules on the line can be restricted to intervals and
  copied to rings or extended again, changing colours only
  within distance $M$ of cuts. Proper colourings of fixed
  powers of the line or cycle with more colours than the
  maximum degree have this property by greedy completion.
  With no such labels this condition is empty.

Write $e$ for the thermodynamic ground energy per site. Assume
this limit exists, as it does for fixed finite-range physical
interactions. For some constant $c>0$ independent of $M,\epsilon$,
all rings longer than a polynomial in $M$ satisfy
$$
 \begin{array}{rl}
 |E_L-eL|\le P(M)\epsilon,& b\mid L,\\
 E_L-eL\ge c,& b\nmid L .
 \end{array}                                                       \tag{2}
$$
On compatible rings, for **every** ground state in this frame
there is a random phase such that the indicator at any prescribed
site agrees with that phase except with probability
$P(M)\epsilon$. The phase is common to the whole ring. For any
$k$ prescribed sites the joint error probability is at most
$kP(M)\epsilon$, independently of their separations. This does
not claim a small probability of any error anywhere on a long ring.

If the indicator is conserved at each site and a nonperiodic
indicator restriction of fixed width forces a nonzero cost within
a fixed distance, every wrong indicator sector pays at least a
constant times the number of such bad windows above $eL$.
Count windows of length $b+1$ or longer so a wrong pattern has
at least one. The constant can depend on the fixed widths.

The reasoning uses the [open surface argument](../qubit_tag_gap_20261219/README.md)
and [overlapping interval localization](../marker_order_20261218/README.md).
Here the indicator can fluctuate and its perfect subspaces need
not be invariant.

## 1. Local bulk subtraction with auxiliary colours

The lower bound and a perfect basis trial give $|e|\le M\epsilon$
after enlarging $M$ by a fixed factor if needed. Define $A_m$ as
the minimum over auxiliary schedules and states of the open sum
on $m$ sites retaining only centers whose radius-$s$ windows fit.
Choose $s$ large enough to include every dependency of a retained
term. Use restrictions of valid line schedules. Then
$$
                     A_m\ge em-P(M)\epsilon .                     \tag{3}
$$
Indeed take a record minimum of $A_m-em$ over shorter lengths,
including $A_0=0$. For each fixed polynomial end width $q$ the
expected sum of costs on the first $q$ retained centers in an
open minimizer is at most
$(A_m-A_{m-q}+q\epsilon)/c_*\le P(M)\epsilon$. Dropping these
centers leaves a permitted shorter open sum. The same argument
works on the right. Lengths too short for both end buffers are
covered by (1) directly.

Well inside each end choose a window of length $O(M+b)$ with
enough room for a cut, all affected supports, enlarged neighbouring
costs and any colour changes. For example widths $100(M+b)$
with margins of that order suffice. With probability
$1-P(M)\epsilon$ both windows have zero costs. Some pair of fixed
phases on these windows has probability bounded below by a constant.
Condition on that event. The cost of projecting onto the event
and its complement together is at most $P(M)\epsilon$ by (1)
on the terms touching the tests, taking absolute amplitudes.
The complement has at least the minimum times its probability,
so the normalized desired branch also costs at most
$P(M)\epsilon$ extra. The same argument works on ground states
of rings whenever expected costs in those windows and their
enlargements obey this bound.

Cut on cell boundaries deep in the two perfect buffers, trim
the ends and join arbitrarily many independent copies of the
retained state. Tracing out the removed sites is allowed. All
lost centers cost at most $\epsilon$ each by the lower bound
of (1). All new or recoloured terms cost at most $M\epsilon$
each by the absolute bound, since they have zero costs in
their full neighbourhood. Only $P(M)$ terms per copy are involved.
Taking the many-copy limit proves (3) at the record lengths,
hence everywhere.

For a normalized state set $F=\langle H\rangle-eL$. Applying
(3) to the exterior of an interval $I$, with a boundary layer
of dropped terms as needed, gives
$$
 c_*\sum_{i\in I}\langle p_i\rangle
          \le F+P(M)\epsilon(|I|+1),\qquad F\ge-P(M)\epsilon .   \tag{4}
$$
The same estimate for a union of $k$ arcs has $|I|+k$ in the
error, by summing over the open exterior components. This proves
the conserved-sector claim. Cover each bad window by its fixed
witness neighbourhood. Each cost can serve at most a fixed
number of windows. The right-hand error is $P(M)\epsilon$
per window, small against the fixed witness gain.

## 2. Uniform energy for a wrong macroscopic phase

For $|I|=R$ write $d_I$ for the minimum fractional Hamming
distance from the $b$ phases of $w$. A real diagonal partition
$\sum_a f_a^2=1$ with a bounded number of components, supported
on $I$ and varying by at most $B/R$ per changed letter, satisfies
$$
 \left|\sum_a\langle f_a H f_a-H f_a^2\rangle\right|
    \le {P(M)B^2\over R^2}\big[F+P(M)\epsilon(R+1)\big]
               \quad (R\ge M).                                   \tag{5}
$$
Each matrix element of a local term is multiplied by
$-\tfrac12\sum_a(f_a(x)-f_a(y))^2$, bounded by $C M^2 B^2/R^2$.
Sum (1) over the affected centers and apply (4). The same proof
works for boundedly many overlapping intervals of comparable
length and their union on the circle.

Distinct phases disagree on at least $\gamma=1/(2b)$ of any
interval longer than $2b$. Fix $0<\delta<\gamma/100$.
Take $R_0$ a sufficiently large polynomial in $M$, divisible
by 16. At $R_j=2^jR_0\le L/2$ put
$\delta_0=\delta$ and
$\delta_j=\delta_{j-1}+\delta/(2j^2)<2\delta$.
Every state supported on $d_I\ge\delta_j$ has $F\ge c_0>0$
uniformly. Here are the details.

At the base scale a zero-cost interval would have at most $2M$
possible wrong sites. Take $2M<\delta R_0$. Equation (4) then
gives a starting lower bound $c_*/2$. For larger intervals take
the left, middle and right halves. If all three distances are
below $\delta_j$ their phases agree on overlaps by the Hamming
separation, and the outer halves contradict the parent event.
For each child ramp its distance from zero weight at
$\delta_{j-1}$ to unit weight at $\delta_j$. Include a fourth
weight one minus their maximum and normalize by the joint
Euclidean norm, at least $1/\sqrt2$. On the parent event the
fourth component vanishes. The three other states have the
previous cost. By (5) with $B=C j^2/\delta$ a valid next bound
is
$$
       {c_{j-1}-P(M)j^4\epsilon/R_j\over
        1+P(M)j^4/R_j^2}.
$$
The losses sum to less than $c_*/4$ by choosing $R_0$ large
enough polynomially and then $\epsilon$ small enough. In this
recurrence $c_{j-1}$ denotes the previous bound, with initial
value $c_*/2$.

Cover the ring by at most eight overlapping intervals of
largest allowed dyadic size $r>L/4$, with consecutive starts
at most $r/2$ apart. If every distance is less than $3\delta$,
the phases agree in all overlaps, which implies $b\mid L$ by
primitivity. On an incompatible ring repeat the partition above
with ramps on $[2\delta,3\delta]$ and use (5) on the full
circle. The last weight vanishes and every other component has
the established cost. This gives the second line of (2).

## 3. Compatible surfaces and simultaneous phase inference

First construct a sequence of arbitrarily long rings with
$E_m\le em+P(M)\epsilon$. Open intervals of any length $n$
have $A_n\le en+P(M)\epsilon$. To see this, split a much larger
ring of length $Kn$ into open pieces, dropping only $O(s)$
terms per piece and applying the lower bound of (1) to them.
The open restrictions have allowed schedules. Let $K$ increase.
Together with (3), dropping fixed end regions now bounds their
expected costs in **every** open minimizer by $P(M)\epsilon$.
Cut as in Section 1 and close the middle as one ring. Its length
$m=n-O(M+b)$ has the desired upper bound and hence must be
compatible by Section 2.

On any ring with this upper bound, a ground state satisfies
$$
                  \Pr(d_I\ge3\delta)\le P(M)\epsilon/R           \tag{6}
$$
at each dyadic size used above. Use $\sin\theta,\cos\theta$ with
$\theta$ ramping from zero to $\pi/2$ on $[2\delta,3\delta]$,
and subtract the actual minimum. The first branch costs a
constant above that minimum per squared norm by Section 2.
The other branch is nonnegative after subtraction. Use (5)
and $F\le P(M)\epsilon$ to get (6).

The top cover therefore has consistent phases except with
probability $P(M)\epsilon/r$. On success define the common phase
from this cover, and otherwise choose any phase. At any fixed
site take nested centered intervals through the dyadic sizes.
Except with probability $P(M)\epsilon$, all their distances
are below $3\delta$ by (6), and the entire base interval has
zero costs by (4). Consecutive choices agree by separation on
the smaller interval. The largest centered interval agrees
with a member of the cover overlapping at least half of it.
The base interval's low interior agrees as well. Thus around
this fixed site there is a whole perfect cut buffer with the
specified common phase, with failure probability at most
$P(M)\epsilon$. No translation symmetry of the rotated state
or its circuit schedule was used.

Now choose any sufficiently long compatible length $L$ and
one of these $m$-rings with $m>2L$. Two specified locations
separated by $L$ have good buffers with consistent phases with
probability at least $1-P(M)\epsilon$. Condition on one such
common phase and the two local zero-cost tests. This is a
measurement on the two buffers only, since the separately
observed phases suffice. Split there at corresponding cell
boundaries and recolour locally if necessary. By (1), (4)
and Section 1,
$$
                     E_L+E_{m-L}\le E_m+P(M)\epsilon.
$$
The lower bound in (4) on the other ring proves the first
line of (2). Applying (6) and the same centered-interval argument
now proves the stated indicator estimates on every compatible
ring. For example one may define a single phase by a whole-ring
nearest pattern instead of the top cover. On its success the
top cover implies whole-ring distance at most $24\delta$, so
that minimizer agrees by separation.

## Check on uniformity

All incidences above involve fixed powers of the local radius,
the support bounds, and fixed geometric sums. In particular the
cut probabilities are bounded below independently of $M$ once
$\epsilon P(M)$ is small, since only $b^2$ possible phase pairs
are involved. The length and error choices can therefore be
made with polynomials, without a compactness argument that
deteriorates exponentially with the interaction radius.
Analytic proof by Codex GPT-6, 2026-12-19. No independent review.

An [extension to small internal costs](DECORATIONS.md)
allows a second scale for on-cell degrees of freedom,
without dividing the pattern estimates by that scale.
