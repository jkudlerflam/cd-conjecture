# An all-period energy bound for changes of particle residue

## Statement

**[Proved]** Use the [leading qubit resonance coefficient](../qubit_graph_20261218/README.md)
at zero slope with no one-body detuning, on an open interval or
a ring $L>2D+2$, $D=2^{\lceil\log_2m\rceil}$. Denote it by
$K$ and put $t=t_m>0$. This is the effective operator of the
one-site uniform nearest-neighbour Hermitian qubit parent,
at its first kinetic order only. A configuration $U$ has
consecutive gaps $d=m$ or $d>D$. Count the wrapping gap
on rings with at least two particles. Call a gap mixed if
$m\nmid d$ and let $k(U)$ count these gaps. For a mixed
gap write $d=d_0+mh$ with $D<d_0\le D+m$ and $h\ge0$.

The following are operator inequalities with diagonal right sides:
$$
 K\ \ge\ \frac{t}{6}\sum_{\text{mixed gaps}}\frac1{(h+1)^2}
    \ \ge\ \frac{t m^2}{6 L^2}\, k(U)^3 .                        \tag{1}
$$
The constants in units of the hopping rate apply to **every**
primitive angle at every period. In particular a nonzero density
of changes of residue costs positive energy density. For each
fixed period the strictly positive gap of $K$ is of order
$t m^2/L^2$. This concerns the leading coefficient, with the
[extra incompatible-ring splitting](../qubit_dyadic_20261218/README.md)
kept separate.

## Each mixed minimal gap costs at least one hopping unit

Consider just two particles at $0,d_0$ on the open interval
$[0,d_0]$. The [consecutive cost](../qubit_graph_20261218/POTENTIAL.md)
$W(d_0)$ equals their entire leading diagonal energy. Both
inward hops are forbidden since $d_0-m\le D$ is not $m$,
and there are no outward destinations. Take any analytic lift
realizing the leading cost. Restrict the physical bond sum
to $[0,m]$ and the amplitudes to the spectator configuration
having just $d_0$ occupied outside this interval. This retains
only a subset of the nonnegative physical squared residuals.
Its local leading vector is a single at the left endpoint,
so the isolated interval variational minimum is $t$.
Consequently $W(d_0)\ge t$. For $d_0>2m$ one can also use
$[d_0-m,d_0]$ with the opposite spectator. The two bond sets
are disjoint, giving $W(d_0)\ge2t$ there.

## One-dimensional estimate with a marked gap

Lift configurations to copies with a marked mixed gap.
Fix its left endpoint, its residue difference and all particles
except its right endpoint. Moving the latter toward the left
endpoint in steps of $m$ runs through every $h$ down to zero.
The gap immediately after the moving particle increases by $m$,
preserving admissibility even from $m$ since $2m>D$.
Thus each such line has consecutive coordinates $0,\ldots,H$,
ending at the next particle or the open boundary as constrained
by the gap rules. On a ring use the forward arc and the cyclic
order starting at the marked left endpoint. This works also
for two particles, with the complementary gap changing oppositely.

For amplitudes $x_h$ put $y_0=x_0$, $y_j=x_j-x_{j-1}$.
Cauchy--Schwarz with weights $\sqrt{j+1}$ gives
$$
 |x_h|^2\le 2\sqrt{h+1}\sum_{j=0}^h\sqrt{j+1}|y_j|^2.
$$
After division by $(h+1)^2$ and summation, use
$\sum_{h\ge j}(h+1)^{-3/2}\le3/\sqrt{j+1}$
to obtain a bound by $6\sum_j |y_j|^2$.
Each initial term is paid for by its marked gap cost.
Each undirected hopping edge occurs at most once, since
its backward orientation determines the moving particle
and its predecessor. Summing over the marked lines gives
the first inequality of (1). For the second use convexity
and $\sum_{\rm mixed}(h+1)\le L/m$.

## Consequences

* At fixed $m$ all mixed configurations have a lower
  energy bound on their invariant span of $tm^2/(6L^2)$.
  With no mixed gap on an open or compatible chain the
  particles lie on one residue. There $K$ is the usual
  symmetric exclusion Laplacian on a path or cycle of
  length $L/m+O(1)$. Its inverse-square gap follows by
  comparing all transpositions to paths of neighboring
  swaps, as in the [parent proof](../qubit_parent_gap_20261218/README.md).
  The upper bound follows already from the one-particle
  wave. On incompatible rings every configuration of two
  or more particles has a mixed gap, and the one-particle
  graph is $\gcd(L,m)$ cycles of length $L/\gcd(L,m)$.
* A perturbation with matrix elements between configurations
  both marked at a mixed gap of $h\le H_0$, of modulus at
  most $J$ and with at most $B$ incident elements per such
  marked gap on either side, has absolute quadratic form
  at most $6B J (H_0+1)^2 K/t$. This follows by bounding
  each cross product by the mean of the squared moduli.
  For $h=0$ contacts alone the same proof gives $BJ K/t$
  directly from $W(d_0)\ge t$. Below relative bound one,
  the exact zero space stays unchanged. Moves connecting
  to a configuration with no such mixed gap are outside
  this result.

## Provenance and scope

Codex (GPT-6), 2026-12-18. Analytic proof. The
[earlier period-three and period-four analysis](../qubit_resonant_liquids_20261116/DERIVATION.md)
uses qualitative gap reduction. Here the contact comparison
and weighted estimate are quantitative and apply at every
period. No microscopic thermodynamic stability theorem,
Virasoro charge or independent review is claimed.
