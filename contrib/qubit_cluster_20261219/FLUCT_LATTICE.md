# Integer probabilities and count entropy on the fluctuation scale

**[Proved.]** Take the [physical qubit or symmetric gas hypotheses](FLUCT_FIELD.md)
in strict occupation, strict vacuum or near attractive coexistence.
The zero-mass edge is excluded. Fix $d$ disjoint bounded intervals
$I_i$ of positive lengths $l_i$ in scaled coordinates, using
half-open endpoints. Here $d$ counts intervals. The physical
on-site dimension remains two. Let $Y_i$ be their integer counts
at lattice spacing $\lambda/Z$, $Z=\sqrt{\log(1/\lambda)}$.
Use the actual $a,p$ in (FF1) and let $V$ be the covariance
matrix given by polarizing $\mathcal V$ there on the indicators.
Write $G_Z$ for the componentwise nearest-integer rounding of
a real Gaussian with mean $Zp l$ and covariance $ZV$.
Let $B$ denote the joint [vacuum process law](FLUCT_VAC.md)
on the same intervals, including their separations. Drop
unavailable components. With natural logarithms,
$$
 \begin{aligned}
 d_{\rm TV}(\mathcal L(Y),a G_Z+(1-a)B)&=o(1),\\
 H(Y)&=H_2(a)+(1-a)H(B)
        +\frac a2\log\!\big((2\pi e_{\rm nat} Z)^d\det V\big)+o(1).
 \end{aligned}                                                    \tag{FL1}
$$
For a single interval we also have the uniform local limit
$$
 \sup_{j\in\mathbb Z}\left|\sqrt Z\,\Pr(Y=j,D)
          -a\,\varphi_V((j-Zpl)/\sqrt Z)\right|=o(1),             \tag{FL2}
$$
with $\varphi_V$ the centred normal density. Here $D$ is
the occupied label using that same interval, or the whole
event in strict occupation. No removal of number averaging
is required. These are count entropies.

## A parent containing the sample

In the gas use an interval of $S J_1$ sites, with
$J_1=\lfloor1/\lambda\rfloor$ and $S$ a fixed multiple
of a dyadic $s\asymp Z$ below the cutoff in
[(SQ1)](ROOT_PRESSURE.md). Choose the multiple large enough
that the sample fits and at least half the parent is unused.
Write $N$ for its count. In regimes with an occupied branch
let $D'$ be $c_1 S<N\le C_1 S$ with $c_1=p_0/2$ near
coexistence as in [(DB1)](DETUNED_BOX.md) and below half
the least $p$ otherwise. Use $C_1$ larger than twice the
largest $p$. We have
$$
 \begin{split}
 \mathbb E[N;(D')^c]&\le C,\qquad
 \mathbb E[(N-pS)^2;D']\le C Z,\qquad
                 |\Pr(D')-a|\le C/\sqrt Z,\\
 \mathbb E[N_\perp; N\le C_1S]&\le C,\qquad
 \mathbb E[(Y_i-Zp l_i)^2;D']\le C Z .                            \tag{FL3}
 \end{split}
$$
All constants may depend on the intervals. The orthogonal
population bound follows immediately from [(WT1)](WEIGHTED.md).
Consequently for **any** subregion occupying fraction $r$
of the parent its count $L$ satisfies
$\mathbb E[(L-rN)^2;N\le C_1 S]\le CZ$ by the two-mode
[imbalance estimate](ROOT_COUNT.md#no-concentration-of-the-occupied-mass-on-a-few-counts).
This uses only the constant vectors in the two parts.

For clarity, decompose into the fixed number of cells
of size $s J_1$. For the upper tail $N>C_1S$ use the largest
cell count. It exceeds $C_1s$ and its weighted first moment
is bounded by the sum of the corresponding cell tail moments,
each bounded by (SQ1) and the squared deviation there. For
$N\le C_1S$, outside probability $O(1/Z)$ all cell densities
differ from the parent density by less than a fixed small
$\eta$, by imbalance. By (SQ1) each cell lies within $\eta$
of $p$ or, near coexistence, of zero except with this same
order of probability. Choose $3\eta$ below both gaps to
$c_1$. Thus on the good event every cell is in the same
component as the parent. Sum the low cell first moments
or bound the squared sum of high cell deviations by the
number of cells times their sum of squares. The exceptional
event below the upper cutoff costs $O(1)$ and $O(Z)$
respectively. This proves the first two bounds. Use the
total density for the third near coexistence and the
exceptional probability in strict occupation. Imbalance
then gives the final bound since $rS=Zl_i+o(1)$ for each
sample. In strict vacuum take $D'$ empty and simply sum
the cell first moments.

By (FL3) any one local threshold at coexistence differs
from $D'$ with probability $O(1/Z)$, using Markov on
the low part and the squared deviation on the high part.
In strict occupation the discarded probability is also
$O(1/Z)$. Thus (FF1) and (FV1) hold with the parent labels.

## One-step regularity in every direction

Put $P(y)=\Pr(Y=y,D')$, extended by zero on the full integer
lattice. We claim for each coordinate vector $e_i$ that
$$
   \sum_y |\sqrt{P(y+e_i)}-\sqrt{P(y)}|^2\le C/Z .               \tag{FL4}
$$
Pair interval $i$ with the unused region of the parent.
Let $r$ be its fraction of that pair. Both $r$ and $1-r$
are bounded below. The normalized difference mode
$\sqrt{1-r}\,b_i-\sqrt r\,b_{\rm unused}$ of their two
constant annihilators is orthogonal to the parent constant.
Its expected occupation on $D'$ is bounded by (FL3), as
is the expectation of the sum of the pair's two internal
nonconstant occupations $k_i+k_u$.

Work in sectors of fixed $N$ on $D'$, fixed remaining
sample counts and fixed $k_i,k_u$. Purify within these
projections, writing $v_j$ for the vector at $j,m-j$
in the two constant modes, $m$ fixed in each sector.
Then $Y_i=j+k_i$ and
$$
 \sum\|\sqrt{(1-r)(j+1)}v_{j+1}-\sqrt{r(m-j)}v_j\|^2\le C,\qquad
 \sum (j-rm)^2\|v_j\|^2\le C Z .                                \tag{FL5}
$$
The first sum is the difference occupation, with edges
$0\le j<m$, summed over sectors. The second uses imbalance
of each part relative to the parent and
$\mathbb E[(k_i+k_u)^2;D']\le C Z$ by the count cutoff.
The pair count is at least a positive multiple of $Z$
except on mass $O(1/Z)$ by imbalance and the parent lower
cutoff. Thus $m\ge c Z$ except on mass $O(1/Z)$ too.

Extend vectors by zero. On $m\ge cZ$, $|j-rm|\le c' Z$
for sufficiently small $c'$, both edge coefficients are
comparable to $\sqrt Z$ and their difference is bounded
by $C(1+|j-rm|)/\sqrt Z$ by subtracting squares.
Equation (FL5) gives $\sum\|v_{j+1}-v_j\|^2\le C/Z$ there.
The other edges obey the same summed bound by the omitted
mass and the second moment, using $c'Z-1$ at the boundary.
Group the vectors by $Y$, with the same auxiliary sector
indices on each coordinate line. Taking the norm only
decreases differences, proving (FL4).

## From weak to local convergence

Take the histogram of $P$ centred by $Zpl$ and scaled
by $\sqrt Z$, spreading each atom uniformly over its
cube of side $1/\sqrt Z$. These densities are tight by
(FL3). By Cauchy-Schwarz and (FL4) the sum of absolute
one-step differences of $P$ is $O(Z^{-1/2})$ in each
direction. Thus translation by $v$ changes a histogram
by at most $C\|v\|_1$ in $L^1$, by telescoping and linear
interpolation for the fractional step. Approximating by
averages on a fixed fine grid over a large cube now gives
$L^1$ compactness. Along any convergent parameter and weight
subsequence the only possible limit is the corresponding
weighted Gaussian by (FF1). The covariance stays uniformly
positive definite by compactness, since the spectral
multiplier is positive almost everywhere and nonzero
linear combinations of the indicators have positive norm.
The rounded Gaussian histograms converge in $L^1$ to
that same limit when multiplied by $\Pr(D')$. This proves
the occupied mass comparison in (FL1).

In one dimension interpolate the square roots of the
histogram heights linearly between centres. Their squared
$L^2$ derivative norm is bounded by (FL4) times $Z$.
Hence they have a common $1/2$-Hölder bound, bounded
suprema by their $L^2$ norms and uniformly small tails by
tightness. Their squared values thus converge uniformly
to the limiting weighted density by the histogram limit.
The $O(1/Z)$ change of label preserves (FL2).

## Entropy without a rate of convergence

For each coordinate, summing the maximum of $P$ along
each parallel lattice line gives at most $C/\sqrt Z$ by
the one-step absolute difference bound and telescoping.
The same holds for $\Pr(D')G_Z$ by integrating Gaussian
first derivatives over translated cubes. Remove the common
mass of these two subprobabilities. Either residual $T$ of
mass $b'=o(1)$ satisfies, when $b'>0$,
$$
 d(\tfrac12\log Z+\log b'-C)
   \le H(T/b')\le d(\tfrac12\log Z+\tfrac12\log(1/b')+C).
$$
Indeed each conditional coordinate entropy given all the
others is bounded below by minus the log of the average
conditional maximum by Jensen. That average is at most
$C/(b'\sqrt Z)$ by the line bound. Sum using the chain
rule and conditioning. For the upper bound use (FL3)
or the Gaussian second moment, add independent uniform
noise of width one, and use the Gaussian entropy bound
in each coordinate. Thus the weighted conditional entropies
differ by $o(1)$ even including the mixing cost at most
$H_2(b')$. Uniformly in the fractional centres,
$$
 H(G_Z)=\tfrac12\log((2\pi e_{\rm nat} Z)^d\det V)+o(1).
$$
This follows by integrating the centred histogram entropy,
using dominated convergence with a Gaussian tail and
subtracting the log cube volume. Replacing $\Pr(D')$
by $a$ costs $o(1)$ by (FL3).

The vacuum sublaws converge in total mass by (FV1) and
have bounded weighted first moments by (FL3). Their
weighted conditional entropies therefore agree up to
$o(1)$, by the same common-mass argument with geometric
entropy bounds $O(1+\log(1/b'))$ on each normalized
residual coordinate. This remains true for unequal
component weights by comparing subprobability entropies
and using continuity of $x\log x$ at zero. The parent
label has conditional entropy $o(1)$ given the local
counts, by the one-interval classifier above. The chain
rule gives (FL1).

Finally the [physical transfer](FLUCT_FIELD.md#transfer-to-physical-counts)
costs a positive power of $\lambda$ times a polynomial
in $Z$ in count variation and scaled density. This preserves
(FL2), and the $O(Z)$ first moments and geometric entropy
bound preserve (FL1). The variance and thermal laws use
the actual shifted parameters throughout.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
