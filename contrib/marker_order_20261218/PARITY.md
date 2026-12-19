# A unit-scale carrier parity gap and a string estimate

## Statement

**[Proved]** In the [six-state model](../d6_trimer_20261218/README.md)
write $N_J$ for the total number of carriers $A,B,X$ on $J$.
Fix the finite controls in their stated ranges and take $t$
sufficiently small and the ring sufficiently long, with independent
thresholds. Neither a spacing inequality nor divisibility of
$L$ is needed here.

* In the sector of **odd** total $N$ the ground energy is at
  least $c>0$ above the unrestricted minimum. This cost is
  independent of the small scale $\tau=h^2 t^{20}$.
* In every ground state and on every interval $J$, including
  intervals of arbitrary growing length,
  $$
          1-\langle(-1)^{N_J}\rangle\le C t^{20}.                 \tag{1}
  $$
  In the rotated state the right hand side improves to $Ct^{27}$.

## Cumulative parities

The [rotation](../d6_uniform_20261218/README.md) preserves total
carrier parity because it creates or removes pairs. Work in the
rotated frame. Lift a word to the line and assign a sign $u_j$
to each bond, starting with $u_0=1$, with
$u_j/u_{j-1}=(-1)^{N_{\{j\}}}$. Then $u_{j+L}=(-1)^N u_j$.
For bond intervals $I$ of length $R$ take
$$
  d_I=\min_{\sigma=\pm1}
             \#\{j\in I:u_j\ne\sigma\}/R .
$$
A common change of sign is immaterial. These are the two
constant templates at separation one. As in the
[height argument](CHARGE.md) the overlapping interval proof
uses only the distances and their variation. On support
$d_I\ge\delta>0$ at a fixed base length $R_0$, there must
be at least one carrier in the interval. By the
[rotated count bound](CARRIERS.md), $1\le C(E+t^{27}R_0)$
for total excess $E$. Thus the base cost can be chosen positive
before fixing $R_0$, taking $t$ sufficiently small afterwards.

For the partitions of the [criterion](README.md) at scale $R$
the localization error is bounded by
$$
      C(B/R)^2(E+t^{27}R),                                      \tag{2}
$$
where $B/R$ is the variation bound per changed bond sign.
Here are details to account for the large physical coefficients.

* In $H_0$ only the bounded carrier walks and bridges move
  carrier positions. Their input and output both have a carrier
  on the bond. They change at most one sign up to a common sign.
  The two endpoint probabilities and the local rotated count
  prove (2) for them.
* The adjoint lifts in (2) of [the local expansion](LOCAL.md)
  preserve the set of carrier sites and commute with every such
  partition. For the remaining terms use (3) of
  [the carrier proof](CARRIERS.md) locally. Every labelled term
  preserves total parity, since all generator pieces do. A term
  on an interval $X$ changes at most $|X|$ signs up to a common
  sign. It contributes only if its range reaches the test.
  Fix the exterior word and the parity on $X$, and subtract
  one reference value from each partition function on this block.
  In the double commutator the reference cancels. Each resulting
  multiplier has norm at most $CB|X|/R$ and commutes with the
  counts. Consequently the local form estimates acquire a
  factor at most $C(B|X|/R)^2$. Explicitly, in a mixed matrix
  element of a term use its two input and output projectors as
  in the carrier proof, taking the multiplier norm on each
  vector. For a one-sided square use the same argument with
  both powers of the multiplier on that side. Sum over the
  exterior blocks before applying the count estimates. The
  extra $|X|^2$ is absorbed by the exponential decay. The local
  bound on $N+UM$ of that proof then gives (2), with $M$
  there denoting adjacent carrier pairs.

In particular the criterion holds with energy scale one and
bounded $\eta$. For small fixed $\delta$ and large even $R_0$
the compressed cost is at least $c_1>0$ at threshold $2\delta$
for all dyadic $R=2^j R_0\le L$. Retaining the sharper error
in (2) for the final sine and cosine partition gives
$$
   c_1\Pr(d_I\ge3\delta)\le E+C_\delta R^{-2}(E+t^{27}R).         \tag{3}
$$

## Odd sectors and uniform control of strings

Take a bounded cover with dyadic $L/8<R\le L/4$ and successive
overlaps of length at least $R/2$ as in
[the ring argument](RINGS.md). If all its distances are below
$3\delta$ the majority signs agree on every overlap, including
the translated copy of the first interval. Odd total parity
forces failure. Summing (3) gives the asserted gap.

In a rotated ground state the probability of a failure on
a fixed interval at scale $R$ is at most $Ct^{27}/R$.
For either of two specified bonds take nested intervals centered
there, starting at $R_0$ and ending at the cover scale. Include
the entire cover. Choose a covering interval with the bond
in it and overlap at least $R/2$ with the final centered
interval, lifting through the cut if necessary. The nesting
and cover imply agreement of all majority signs if every
test passes, since disagreements would require at least half
the smaller interval's length in errors while the budgets
sum to at most $9\delta$ times that length for nested pairs.
The total failure probability is $O(t^{27})$ by summing the
geometric series. Each initial interval contains no carrier
except with probability $O(t^{27}R_0)$ by the rotated bound.
Thus the two specified signs agree with probability at least
$1-Ct^{27}$. The full parity is even, so either arc between
them gives the same string.

Finally let $P$ project onto odd $N_J$. A generator piece
commutes with $P$ if supported wholly inside or outside $J$.
Summing over the two cuts gives
$\|e^S P e^{-S}-P\|\le C t^{10}$ by exponential locality and
the commutator integral. The triangle inequality on the
projected vector gives physical odd probability at most
$(C t^{27/2}+Ct^{10})^2$. This proves (1).

## Scope and provenance

Codex (GPT-6), 2026-12-19. Analytic proof. Total carrier
number itself fluctuates. Its parity gap and the separate
[material gap](CHARGE.md) leave the two data occupations and
their low-energy excitations available.
