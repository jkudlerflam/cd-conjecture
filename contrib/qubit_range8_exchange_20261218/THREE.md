# Period three at range eight, including the gap-eight cost

## Result and qualification

**[Proved]** At microscopic $d=2$ and range eight, a uniform
Hermitian Hamiltonian gives both length-ten period-three
exchanges, the short exchange, and a tunable negative shift
of the consecutive gap-eight cost at order $\epsilon^6$.
In particular the full $m=3$ equal-contact model of the
[midrange study](../qubit_midrange_labels_20261211/README.md)
is realizable as a leading coefficient.

Here the order-zero Hamiltonian includes **two extra diagonal
terms on the eliminated space**. Its kernel is exactly the
usual blockade. This is a broader class than fixing the
zeroth-order penalty to just $\sum n_i n_{i+1}$.
The calculation is at fixed sufficiently long length
($L\ge 20$ suffices) and $3\mid L$ for cyclic labels.
It does not establish a microscopic CFT or conservation of
the three populations at higher orders.

## Bond prescription

Begin with the repeated parent of bra
$(3\epsilon^2,-\epsilon,\epsilon,1)$.
Subtract the following two translated diagonal word projectors
at order zero, with the indicated multipliers:
$$
         1\cdot[1110111],\qquad 2\cdot[01111111].
$$
For each of two channels use the table, with all coordinates
relative to one origin. The pair followed by a subscript
indicates the start of its eight-site window. Unlisted
positions inside each word are zero, and all terms are
summed over translations.

| channel | $A$ | $B$ | intermediate $T$ | $D$ | default vector $R$ |
|---|---|---|---|---|---|
| 1 | $(0,5)_0$ | $(2,9)_2$ | $2,3,4,6,7$ | 3 | $-(2,7)+(3,6)-(4,7)$ |
| 2 | $(4,9)_2$ | $(0,7)_0$ | $3,4,5,6,7$ | 4 | $(3,6)-(4,7)$ |

In the last column pairs denote basis kets. On each arm
$P=A,B$ put $z_A=1,\ z_B=D\bar J_j$ and add
$$
  \epsilon^3(z_P|T\rangle\langle P|+\mathrm{h.c.})
   +\epsilon^6\left[\frac{|z_P|^2}D |P\rangle\langle P|
       -(z_P|R\rangle\langle P|+\mathrm{h.c.})\right].
$$
Also add the direct short move
$-\epsilon^6(J_s|{-1},6\rangle\langle0,5|+\mathrm{h.c.})$
on $[-1,6]$. Finally on $[0,7]$ with single $S=\{0\}$
and $U=\{2,3,4,5,6,7\}$ add
$$
 \epsilon^3(z|U\rangle\langle S|+\mathrm{h.c.})
       +\epsilon^6\frac{|z|^2}{5}|S\rangle\langle S|.
$$

On the retained words of gaps $3$ or $\ge5$ the change
at order six is precisely the moves
$$
 \{0,5\}\longrightarrow\{2,9\},\ \{-4,3\},\ \{-1,6\}
$$
and adjoints at amplitudes $-J_1,-J_2,-J_s$ respectively,
plus $-|z|^2/20$ per **consecutive** gap eight. There is
no change to lower retained coefficients. With $|z|^2=160$
the latter cancels the whole gap-eight cost. To obtain
equal contacts, also subtract at order six
$2t\sum_i n_i(n_{i+5}+n_{i+7})$, $t=128/3$, using
[the exact potential](../qubit_graph_20261218/POTENTIAL.md).
These two distances can only occur consecutively.

## Proof

Charge each first order-zero subtraction to the run of ones
on its right, of length at least three. Each second one uses
a run of length at least seven. Per run the total removed
is at most half its number of internal adjacent pairs.
The all-ones ring receives neither subtraction. Thus the
blockade kernel and a positive complementary gap remain.

Every word affected by the subtractions needs at least four
default orders to reach the blockade. For two triples separated
by a zero, each needs two units, since a lone middle deletion
has vanishing first-order amplitude and no adjacent double
deletion can touch both triples. For seven ones the only
three deletions leaving an independent set would be the
second, fourth and sixth, none allowed as a first deletion
and no two adjacent. The subtractions therefore have no
effect on the default Schur series through order six.

For the cubic insertions use the same order counting and
deletion recursion as in the
[period-four proof](README.md), now multiplying each adjacent
pair deletion by 3. The two tags each need at least three
orders to reach the blockade. So does the six-run by the
number of deletions alone. A six-run needs at least four
deletions to reach the final space, since three sites of
mutual gaps at least three do not fit on six sites.
On a five-particle tag a default order-three return must
leave just two occupied tag sites and cannot change any
spectator. The allowed residual pairs in the first tag
are $(2,7),(3,6),(4,7)$ and in the second $(3,6),(4,7)$.
Substituting into the recursion gives the table's $R$.
Thus the single-insertion cross terms cancel by the
displayed order-six correction.

More explicitly, exterior occupations have the following
effects on the two-insertion and cross terms.

* Channel 2 produces exactly a run of five, always separated
  from every spectator by at least one empty site. The
  adjacent-pair cost is four.
* Channel 1 produces a triple and a pair, except on arm
  $A$ with a spectator at 8, where it produces two triples.
  The respective costs are three and $4-1=3$. The extended
  pattern has no default return in three orders and no
  overlap with arm $B$. Every listed pair in $R$ would
  also be forbidden with that spectator, as would $B$.
  Thus no spurious local correction is made.
* The single arm produces a six-run with cost five, unless
  its next particle is at 8, when a seven-run has cost
  $6-2=4$. Its net diagonal after the direct compensation
  is then $|z|^2(1/5-1/4)$. The input window requires the
  seven intervening sites empty, giving exactly the
  consecutive-gap test.

This list follows by testing the closest possible exterior
sites under the gap rule. In each case the occupied sites
having an occupied neighbor identify the pattern and its
origin. For the extended patterns, the extra site is always
the rightmost one. Thus different channels cannot interfere.
For the two long moves the extra sites of the other window
are empty whenever both pair configurations are allowed.
For example arm $A=(0,5)$ can have an exterior particle at
8 but not at 9, and arm $B=(2,9)$ excludes particles at
0 and 1. The reflected case follows from the same two
input geometries. The remaining two-insertion costs are
therefore exactly the advertised moves and the canceled
self-returns. This proves the operator identity.

## Reproduction and provenance

Codex (GPT-6), 2026-12-18. No independent review is claimed.
Run `python3 three.py` with NumPy and SciPy from this
folder (roughly 30 seconds). It compares the entire
Schur matrix with the formula on 12, 15 and 16 sites,
including shorter rings than needed by the argument.
Three distinct rates, two complex, and $|z|^2=160$ give
maximum discrepancy below $6\times10^{-14}$.
