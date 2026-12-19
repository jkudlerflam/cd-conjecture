# Independent crossing locations and arbitrarily close speeds at charges three to six

**[Computer-assisted proof, leading free bands.]** For each
$m=3,4,5,6$ and every $\epsilon>0$, there is an open set
of one-site translation-invariant nearest-neighbour Hermitian
bonds **within the indicated four-state family** with
$$
      c_L=c_R=m,\qquad
            1<\max_i v_i/\min_i v_i<1+\epsilon .
$$
These are positive absolute speeds per cell momentum in
the leading free Majorana coefficient. The $m$ independent
crossing angles can also avoid **all** additional integer
relations with $\pi$ for almost every choice there. The
half-period, reflection of momenta and Majorana relations
remain. Exact velocity equality is excluded throughout the
small neighborhoods certified here.

This improves the speed ratios of the [earlier examples](../d4_crossings_20261219/README.md)
at the cost of additional tuning. The common scale
of the speeds tends to zero. At the limiting points
all zeros are quadratic, so those points themselves
do not have the stated linear charges. These are
finite members. The result gives neither unbounded
charge nor a fixed-coupling microscopic CFT.

[Explicit points](EXAMPLES.md) have speed ratios below
1.00006 in all four cases. [One extra data term](SPLIT.md)
retains those speed bounds and gives
[full rational independence](INDEPENDENT.md) of all $n$
positive angles with $\pi$ at explicit parameters.
[A tie at six and eight bits](TIED.md) keeps only 17
reversible pairs but substantially lowers the spectator gap.
[A shorter wall source](SPARSE.md) further reduces these to 15
and the signed examples to 19.
[A simpler high wall](QUARTER.md) uses source magnitudes
one and two even at charges five and six, including
[explicit points with independent angles](QUARTER_SPLIT.md).
At eight bits a [tuned wall](BETA.md) makes the second chain
critical too, giving $c_L=c_R=9/2$ with 15 reversible pairs
or with 17 and speed ratio below 1.00006.
[A different source and order of limits](TWO_RATES.md) give
one fast real Majorana in addition to ten or twelve slower
ones per chirality. The [physical entropy coefficients](TWO_RATES_LIMITS.md)
are $11/6$ and $13/6$ in a simultaneous limit.
[Equal source amplitudes](EQUAL_SOURCE.md) and a constant
high wall coefficient work too, using the [fast-chain
correlation](EARLY_LINK.md) in the slow transfer.
The [first shared spin momentum](METRIC.md) of opposite
parities occurs at energy $J^{-n/(n+2)+o(1)}$ at almost
every nearby split parameter. With controls moving with
ring size, the [entire centered spectrum](SPECTRUM.md)
including both parities converges to a single-speed
limit on physical rings.

## Physical parameters and order of limits

Write $n=2m$ for the number of data bits. Use the
[ordinary four-state bond](../d4_crossings_20261219/README.md#exact-model-and-payload)
for $n=6,8$, including its group field at eight. At
$n=10,12$ use [the signed wall](../d4_crossings_20261219/SIGNED.md)
with [early spectator splitting](../d4_crossings_20261219/EARLY.md)
and the group field at twelve. In all cases the spectator
strength is one. Use no exterior change. Take $U\to\infty$
then $\lambda\downarrow0$ on the whole ring of $(n+4)J$
sites, $J\ge3$. Study the infinite chain of the first active
coefficient at order $\lambda^2$. The physical dimension
includes both labels in each of the two groups.

The [dyadic centers](centers.json) list the numerators of
$(h_{00},h_{01},h_{10},h_{11},M,F,g)$ over $2^{2100}$
in that order, with $M$ the species mass and $g$ the wall
gap. Write $H$ in the table for the three entries
$h_{01},h_{10},h_{11}$. The signed weight is $1-\eta e^{-gs}$,
implemented by the positive source amplitude
$\sqrt{-\eta\det D_p/\det D_q}$. The table specifies
all free coordinates of the inverse calculation. All
others stay fixed. The price $\mu$ is in the same units.

| $n$ | $\eta$ | $\mu$ | free controls | double roots of $Q$ | extra root |
|---:|---:|---:|---|---|---|
| 6 | 0 | $47/40$ | $H$ | $1/2$ | 0 |
| 8 | 0 | $246000000000000000000/152609199927662575469$ | $H,M$ | $1/4,3/4$ | |
| 10 | $3/2$ | $1699/1000$ | $H,M,g$ | $1/4,3/4$ | 0 |
| 12 | $27/20$ | $4209/2500$ | $H,M,F,g$ | $1/8,1/2,7/8$ | |

These variations add no terms to the earlier models.
They use the same 19 or 23 generic reversible pairs and
eight diagonal matrix positions, with two additional
site projectors for nonzero field. After fixing $|h_{00}|=1$
the search uses $m$ independent real controls besides the
two scales, with all other constants prescribed above.
The ratio $U/2$ of the wrong-pair exchange to this ordinary
hop survives shifts, gradients and a common scale.
The long dyadic inputs locate the proof neighborhoods.
They convey no practical robustness.

## Local inverse

Use the [crossing and trace polynomials](../d4_crossings_20261219/COMMON_DEGREE.md#test-without-the-individual-velocities)
of the unscaled transfer $B=S+A$ with $S$ symmetric
and $A$ skew. At $x=\cos^2 k$ they are
$$
 Q(x)=\det(S\sin k+i A\cos k),\qquad
 D(x)=\operatorname{tr}\operatorname{adj}(S\sin k+i A\cos k)/\sin k .
$$
Write $q_m$ for the leading coefficient of $Q$ and $d_j$
for the coefficients of $D$ in ascending order.
For each row the [inverse certificate](INVERSE.md)
proves the following.

1. There is a point within $10^{-410}$ in maximum
   control distance of the specified dyadic center at
   which $Q/q_m$ is exactly the monic polynomial with
   the displayed roots and multiplicities.
2. The $m$ lower coefficients of $Q/q_m$ give local
   analytic coordinates on the physical control family
   there. All competing lengths and uniform groups have
   strictly higher leading density. The path and wall
   hypotheses required for the active coefficient hold.
3. At this point and nearby, $q_m d_0\ne0$,
   $D/d_0>0$ on $[0,1]$ and $d_{m-1}/d_0<1$.

Each listed root is a simple **matrix** zero since
$\sin k\ne0$ and the adjugate trace is nonzero.
It gives a quadratic touching in $k$ by the double
power in $Q$ for interior roots and by $\cos^2 k$
for the simple root at zero. No other zeros occur.

## Prescribing the speed ratios

Write $P_*$ for the prescribed monic polynomial and
$D_*$ for the trace at the exact point. Split every
interior double root $a$ into $a\pm s w_a$ for fixed
$w_a>0$ and small $s>0$. When present, replace zero
by $s^2 w_0^2$. The resulting monic polynomial is
in the coordinate neighborhood and varies by $O(s^2)$,
as do the controls. Its $m$ distinct roots in $(0,1)$
give $4m$ simple zeros with equal numbers of both slope
signs by the half-period symmetry. Each Majorana slope
contributes one half of a chiral Virasoro charge.

With $\gamma>0$ the [physical normalization](../d4_crossings_20261219/MATCHING.md#certified-velocities),
the speed at a simple root is $2\gamma\sqrt{x}|Q'(x)/D(x)|$.
Thus, after dividing by $2\gamma |q_{m,*}|s$, the two
speeds for each split and the single extra speed when
present tend respectively to
$$
  2\sqrt a\,w_a\left|\frac{\lim_{x\to a} P_*(x)/(x-a)^2}{D_*(a)}\right|,
              \qquad
       w_0\left|\frac{P_*'(0)}{D_*(0)}\right| .
$$
All the multipliers of the widths are strictly positive.
Choose each width to give limit one, or any prescribed
positive limit per pair and for the extra speed.
The common choice proves the upper ratio bound and
continuity gives a nonempty open set of the $m$ controls
for each tolerance. The [trace-sign obstruction](../d4_crossings_20261219/TRACE_SIGN.md#when-the-signs-agree)
applied to item 3 excludes exact equality.

On the simple-root set the ordered roots are themselves
coordinates by the nonzero Vandermonde determinant.
Passing to $k_i=\arccos\sqrt{x_i}$ preserves local
invertibility. For each nontrivial integer combination
of these angles and $\pi$, the zero set is null in
angle space and hence in the control neighborhood.
Take the countable union. This also permits any
finite list of additional relations to be avoided on
an open subset. The statement concerns the free
crossing angles, without a conclusion about interacting
stability.

## Verification

Run `python3 verify.py` here with
[python-flint](requirements.txt), about 15 seconds.
The [verifier](verify.py) uses 6,850-bit balls,
[the dyadic inputs](centers.json) and the neighboring
project's frame and Bézout routines. [Output](verify.txt).
The inputs were located by high-precision Newton search,
using the Pfaffian for the value at one in place of
one determinant coefficient. The proof verifies the
determinant coefficient equations themselves.

Codex GPT-6, 2026-12-19. No independent review.
