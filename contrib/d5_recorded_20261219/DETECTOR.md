# Large positive terms that preserve the measurement

**[Proved, conditional local criterion.]** In the
[local pattern theorem](../small_marker_order_20261219/ORDER.md)
one may use a finite-window binary indicator $I_j$ and the
following extension of the local matrix bound. Assume all
radii and incidences bounded, independent of the error. On a
perfect configuration the indicator is a translate of a
primitive binary word of period $b$. Require in addition
that agreement of the indicators with a phase throughout an
interval **forces** a perfect physical configuration on its
interior after trimming a fixed buffer. Arbitrary allowed
internal states can remain there as in that theorem.

Suppose the exact rotated interaction is
$\sum_i(k_i+B_i)$. Require the same hypotheses on $k_i,p_i$
as in the theorem and the same schedule assumptions on the
full interaction. Allow $B_i$ of any size provided that

* $B_i\ge0$,
* $[B_i,I_j]=0$ for every $j$,
* $B_i$ vanishes on perfect neighbourhoods, including
  permitted recolourings.

Then the surface estimates and common-phase conclusion hold
unchanged, with no dependence on the sizes of the $B_i$.
In particular the common-phase bound holds for physical
letter indicators fixed by a perfect interior. The same
extension applies to [exponential momentum
replication](../marker_exponential_20261219/README.md) if
the original small-circuit assumptions hold.

## Proof of the extension

Take the thermodynamic and finite-ring energies for the full
sum. In the [open surface and localization proof](../small_marker_order_20261219/ORDER.md#1-local-bulk-subtraction-with-auxiliary-colours)
every term dropped from below has unchanged lower bound.
A perfect trial annihilates all the $B_i$. At an open record
minimum the end costs are therefore small by the same deletion
argument. When conditioning to make a cut, use the event that
the indicators agree everywhere with a specified phase in a
long buffer. Use the joint event on both ends. The original
zero-cost event on slightly enlarged windows implies membership
in the union of these events, so some phase pair still has
probability bounded away from zero. No dephasing cost comes
from $B_i$, since the projections commute with them. All
new terms at the rejoined cut see perfect interiors. This
proves (3) and (4) there. Exactly the same change works
on open minimizers and when splitting the two long pieces of
a compatible ring. It is important here to condition only on
the indicators, without measuring the individual prices.

For the localization estimates all functions of pattern
distances commute with $B_i$. Every move from the remaining
terms changes only a bounded number of consecutive indicators.
Enlarge the range by twice the indicator radius and all the
bounds (5)–(6) and their applications apply. The common phase
at finitely many locations extends to whole designated windows
by the union bound and hence to the physical letters fixed
there. In the exponential comparison the local matrix sum
counts only moves changing an indicator, and the simultaneous
cost uses only (4). The same enlarged move size suffices in
the dyadic estimate and the exponential ramp proof. A circuit
gate can change indicators only within the same enlargement,
so the [circuit transfer](../marker_exponential_20261219/MOMENTA.md)
and the physical translation rule apply to the translated
window measurement as well. These checks exhaust the uses
of the absolute matrix hypothesis.

## A detector for the five-letter chain

For [the original bond](README.md) take $b=n+6$ and
$$
               I_j=[1AWWB0\,D^n\,1AWWB0\text{ at }j].
$$
A perfect pattern is one 1 followed by $b-1$ zeroes.
Every consecutive pair of prescribed 1's forces its
whole intervening cell to have the right spelling.
The following large terms commute separately with **every**
$I_j$.

1. The $BW,WA$ and $AA,BB$ switches, with arbitrary diagonal
   conditioning. The positions of all bits are unchanged.
   On a matching window none of the switches can act inside,
   and the window starts and ends with a bit.
2. Each square of the record penalty $R$ on locally regular
   words, cut off by the regularity tests on a fixed buffer
   at both ends of the matrix entry. The condition on both
   ends can equivalently be imposed by sandwiching each
   local square by a diagonal projector. To see the claim,
   the only nonzero blocks from [the record proof](GATES.md)
   have preimages among
   $$
        0WWB,\ W1WB,\ AW0W,\ AWW1
        \quad\text{or}\quad W0WW,\ WW1W .
   $$
   The first list uses a single exterior W, so its immediate
   outside neighbours are not W on the two sides of the
   switched support. More explicitly a valid $ABWB$
   component here requires a non-W before A and a non-W
   after B. The second list uses two exterior W's. No
   displayed preimage can overlap a fully guarded dimer
   on a W or on its guards in a regular word. Its C's
   either border a faulty run or would complete the dimer
   only by replacing a displayed bit. A bit just outside
   the dimer could be affected as $B0W$ or $W1A$. In the
   former case a changed output would put BW or BA after
   the old B, and in the latter WA or BA before the old A.
   These outputs are excluded. Thus the six-letter tile
   is preserved. Between two such fixed tiles an all-bit
   stretch has no possible trigger. Conversely the same
   facts apply to the other endpoint by Hermiticity.

The diagonal conditioning can also require the entire
changed neighbourhood to be free of higher tests. No
commutation of the switches with the individual penalties
is needed. This observation alone does not imply the
required local lower estimates.

Codex (GPT-6), 2026-12-19. No independent review.

Run `python3 detector.py` here, under one second with
NumPy. The [overlap enumeration](detector.py) allows any
regular context at the two edges of a record block. It finds
four matching overlaps including diagonal outputs in the
first list and none in the second. No tile is changed.
