# The two-walker Hamiltonian at finite upper scales

**[Proved, uniform local comparison.]** Use [the pair bond](PAIR.md)
at any fixed $n\ge1$, with either its original or its
[rounded prices](FULL.md), $B=n+6$ and any allowed spacing
price. The first data coefficient $T_J$ is (5). One may
also add $\epsilon^4 h N_0$ on the physical chain for
fixed real $h$, adding $h$ per free zero to $T_J$. Keep
$g\ge0$ fixed. Suppose
$$
            \eta=1/t+t^2/\sqrt U=O(\epsilon^6).
$$
For example $t=\epsilon^{-6}$ and $U=t^6$ suffice. The
hierarchy is large. On sufficiently long compatible rings
$L=BJ$ there is a bounded-depth local circuit, with gates
$I+O(\epsilon)$, giving
$$
 \begin{aligned}
 a&=-B\kappa'\epsilon^2+a_4\epsilon^4,\qquad s=\epsilon^4,\\
 \widetilde H&\ge Ja+sT^{\rm cut}+c\epsilon^2 m_0-C\epsilon^6 L,\\
 \left\|P_*\widetilde H P_*-
     \bigoplus_{b=1}^B(Ja+s T_J)\right\|_{P_*}
                         &\le C\epsilon^6 L .                    \tag{10}
 \end{aligned}
$$
Here $\kappa'$ is the [adjusted spacing slope](../d4_long_marker_20261219/SPACING.md#a-price-and-its-window),
$a_4$ the old scalar fourth coefficient per tape.
Use the [good-cell record](../d4_signed_release_20261219/LOCAL.md)
with $m_0$ sites uncovered, retaining fields on good tapes
and (6) on consecutive good tapes. $P_*$ sums all perfect
origins. Constants can depend on the fixed member.

The alteration of the second square generates a bare entry
of size $t\epsilon^2$ in addition to the high transition.
A norm estimate treating this as a small perturbation of
the old finite-coupling result would fail. Here are the
changes in the local eliminations.

## Removing the new large entries

Use the [short and long output partition](../d4_long_marker_20261219/LOCAL_ROWS.md#partitioning-the-output-of-the-squares)
with the [tied sizes and prices](../d4_long_marker_20261219/TIED.md#uniform-local-bounds).
Write $H,F,G$ for the three kinds of forbidden patterns
priced respectively by $U,t^2,t^2$. The new target is
$\epsilon^2 Y$, $11\to BA$, in the edge rows. Include
all its regular inputs on short blocks in the first
rotation. This adds $O(\epsilon^2/\sqrt U)$ to its
generators and leaves the same local error $O(\eta)$
times identity and high prices. Indeed the new target
has bounded norm without the small prefactor, has the
same charged output requirement and changes only the
interior of a block with fixed data flanks. The first
commutator projects it off the high columns, exactly as
for the other targets.

Use the old hole rotation, then an extra layer with the
following substitutions and their negative adjoints in
the generator, for $b=0,1$:
$$
              1AAAA11b\longmapsto
                 -(\epsilon^2/t)\,1AAAAA0b .                    \tag{11}
$$
Use boundedly many disjoint colours. This commutes with the
leading high rows. Inside the changed region no high charge
can occur on either word, and the unchanged data flanks
separate every outside carrier block. Nor can a charged
exterior edge change a control letter inside these flanks.
As in the old hole rotation, higher commutators on the fast
targets and changes of the bounded targets cost $O(1/t)$
in local row norm.

For precision, let $W$ be the old projected fast columns on
a short output, without $t$, and $R$ the old minimized
slow target there. On locally guarded inputs the first
commutator of $tW$ with (11) only inserts a fast target
from the new hole. The other order vanishes since $W$
annihilates such inputs. On the forward word of (11) the
only new active fast target is $A0\to BA$ on the replaced
pair. The following letter $b$ prevents a second emission
from the hole. It produces the identical high word and
edge as $11\to BA$. Hence after projection the net
new bounded column $\epsilon^2 Y'$ vanishes on every
locally perfect input, by the single-charge test in (4).
On all guarded inputs its pairing with $R$ is unchanged
since $R^\dagger W=0$. The other new commutator entries
require a nearby high or fast failure on the input, with
bounded coefficient after removing $\epsilon^2$. The
estimates also cover projections onto a short block
touching a different substitution, since any surviving
fast output on guarded input must be created at a new
violation.

Here are the absolute estimates when resquaring the rows.

* Keep the old positive high and fast forms with a fixed
  share reserved. Pairing their rows with $\epsilon^2Y'$
  spends an arbitrarily small fixed fraction of the prices
  and $C\epsilon^4$ on the support of the latter input.
  The same support bound covers its square. It is contained
  in a bounded neighbourhood of a failure of perfect spacing
  or of a coarse defect. No error of order $\epsilon^4$
  per site on a perfect word is needed. Terms with an old
  $O(\eta)$ row error are estimated as in the
  [absolute square argument](../d4_long_marker_20261219/LOCAL_ROWS.md),
  keeping $O(\eta)$ per site. On short runs retain
  $\epsilon^2(R^\dagger Y'+\mathrm{h.c.})$ between legal
  endpoints as a bounded local term. Pairings with an
  $H,F,G$ fault at one end cost $O(1/t)$ times identity
  and high prices by the weighted square inequality.
* On long output intervals the extra target, or an
  altered fast column there, requires a nonperfect input.
  Indeed a perfect stretch has only four-runs separated
  by at least three data sites. Even filling a pair of
  data sites or making (11) cannot produce an interval
  of 32 carrier edges there. Spend a sufficiently small
  fraction of the entire old long-interval square and
  $C\epsilon^4$ on that nonperfect input. The remaining
  long payment can be chosen strictly between $w+\delta$
  and $13/50$ for every $n\ge1$. Bounded cross terms
  touching a long flag can likewise be omitted by spending
  a small fraction of its order-one price and
  $C\epsilon^4$ on a nearby nonperfect word. Keep the
  bounded substitutions only where high and long flags
  are unchanged.
* All these inequalities hold with absolute entries by
  bounded local dimensions and the high and fast column
  bounds. A local $C\epsilon^4$ cost on nonperfect inputs
  remains bounded by twice that cost plus $O(\epsilon^6)$
  per site under the remaining gates. Indeed the local
  failure projection changes by $O(\epsilon)$ in norm
  and one squares the vector bound. Thus the failure
  part can be paid after the weak rotations by a small
  fraction of the spacing or coarse prices. The large
  flag prices are preserved by those rotations.

## The bounded coefficient

Use the [one-sided local argument](../d4_signed_release_20261219/LOCAL.md#upper-reduction-and-the-first-gate)
with no reads. In its bounded operator add at degree two
the retained cross term $C_2$, and at degree four the
two fields with local legality checks. The square of the
new target has already been bounded above and below. The
degree-two cross term changes carrier number by two in
either direction. Thus its compression onto the coarse
zero layouts $P$ vanishes. It preserves B-letter parity
on the legal short words. Indeed the nonzero residuals
of a paid run are on a single internal B and on one
consecutive BB starting at index at least 3, by (32).
A BA emission can match a single internal B only with
the rest of the run A. To match consecutive BB it would
need a preceding B on the input, necessarily a singleton,
so the double B would start at site one. This is absent.
The other runs remain unchanged. These properties can
also be imposed in the lift by retaining only the stated
entries. On perfect inputs $C_2$ gives exactly (4).

Make the first bounded-gap rotation of the cited proof.
All first-order entries and the second-order compression
to $P$ are unchanged, including the payments for long
spacings. Now use [its local inverse generators](../d4_signed_release_20261219/LOCAL.md#two-more-rotations-of-bounded-range)
at degrees two and three with the actual $C_2$ included.
The two exterior intact markers localize each inverse
even for a split four-run. The degree parity is still B
parity. With $W_*$ the weak circuit, the residual from
perfect inputs to $Q=1-P$ inside the flag-free short
space is $O_L(\epsilon^4)$, and
$(P-P_*)W_*P_*=O_L(\epsilon^3)$ since no new degree-two
generator acts within $P$.

Complete the square on $Q$ at energy $-L\kappa'\epsilon^2$,
as in [the Schur identity](../d4_signed_release_20261219/LOCAL.md#identifying-the-coefficients-before-estimating-errors).
The quadratic residual costs $O_L(\epsilon^8)$, the
order-two spacing form on the leakage also starts at
degree eight, and the zero-degree action of $PW_*P_*$
is identity with no linear term. Thus the perfect fourth
coefficient is precisely $Ja_4+T_J$ by (4)–(6). Odd
orders through five vanish between perfect words. All
uses of a length-dependent remainder here only identify
coefficients. The old scalar per tape is independent
of length by repeating a periodic perfect calculation
on common multiples.

## Local estimates and consequences

Use the [entry grouping and diagonal closing argument](../d4_signed_release_20261219/LOCAL.md#full-space-estimates)
with Taylor expansion through degree five. The second-order
spacing payments have been reserved. Off-diagonal terms
between failed endpoints have the same bounds as there.
From a perfect endpoint a residual to a coarse defect
starts at degree four, and one to another spacing at
degree four or later, since the third coefficient on $P$
vanishes. Spending a small fraction of the respective
prices $1,\epsilon^2$ costs at most $C\epsilon^6$ on
the perfect end. Between perfect endpoints all residuals
through degree five vanish after subtraction, with the
diagonal telescoping on perfect intervals as in the
cited argument. Bounded-depth remainders now cost
$C\epsilon^6$ per site. This gives (10).

Write $f$ for the physical free energy per $B$ sites,
$f_T$ that per tape. The [defective-record trace comparison](../d4_signed_release_20261219/THERMAL.md#unrestricted-trace-comparison)
applied to (10) gives
$$
 f(\theta)=a+s f_T(\theta/s)+
          O(\epsilon^6+\theta e^{-c\epsilon^2/\theta}),
                   \qquad 0\le\theta\le c_0\epsilon^2 .          \tag{12}
$$
Indeed completing the missing tapes changes $T$ by at
most a constant times $m_0$ and defective records are
bounded by $\binom{L}{m_0}C^{m_0}$. These statements
include $g,h$ of either zero or the permitted fixed sizes.
For $J\epsilon^2$ sufficiently small the entire
$B\,2^{nJ}$ low list agrees after centering and rescaling
by $s$ with $B$ copies of $T_J$ to $O(J\epsilon^2)$
by min-max. For $J\epsilon\to0$ the errors even after
multiplying by $J$ tend to zero. The entropy per cell
in $\epsilon^4\ll\theta\ll\epsilon^2$ tends to $n\log2$
by free-energy secants. No fixed-coupling conformal
limit is assumed.

## Checks

Run `python3 pair_walk.py` here with the standard
library, under one second. [The script](pair_walk.py)
checks (11)'s active targets on all guarded 0,1,A
words at lengths 8–10 and the full physical move
graphs from every pair of tapes through $n=4$.
[Output](pair_walk.txt). The uniform estimates use the
local proof above.

Codex GPT-6, 2026-12-19. No independent review.
