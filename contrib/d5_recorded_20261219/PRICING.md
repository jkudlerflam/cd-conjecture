# Retuning the price to the actual finite read

**[Proved for the leading operator.]** In the
[five-state chain](README.md) change only the marker
price as below. For every even $n\ge2$ the comparison
of all layouts on sufficiently large compatible rings
now works throughout
$$
                       0<t\le2^{-2n-9}.                         \tag{1}
$$
This bound controls **spacing only**. The free mode
count still requires the separate rank test.

**[Computer-assisted.]** With this price both selection
and the [exact transfer test](TRANSFER.md) hold at
$t=2^{-e}$ for the following pairs, including one
additional case outside (1).

| bits $n$ | 2 | 4 | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $e$ | 8 | 17 | 26 | 35 | 45 | 54 | 68 | 78 | 88 | 98 |
| leading $c_L=c_R$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |

The large high penalties and fixed-ring limit order
are unchanged. The price shift can be much smaller
than double precision relative to the price itself.

## Price and bounded change of one tape

Normalize by $S$ as in [the original comparison](BAND.md).
Let $f_t(d,e)$ be the scalar part of the positive
two-tape inverse with the prescribed normalized
probabilities, before the extra empty-tape costs.
Equivalently it is the terminal normalized trace over
all data and both species on each leg. Indeed the
single-leg scalar is species independent and every
surviving nonscalar term is traceless by the
[edge closure](../edge_readout_20261219/README.md).
The exact interchange preserves the scalar, so take
ordinary hopping one. Keep the old $k,u_\beta$ and use
$$
                   \nu/S=f_t(n,n)-(n+6)k.                       \tag{2}
$$
For rational $t$ this is rational by [the heat
pairing](TRANSFER.md#exact-heat-pairing). Use the
formula rather than rounding a printed decimal.

Put $b_t=f_t-f_0$. In either argument, uniformly
in the other argument, we claim
$$
             |b_t(d+1,e)-b_t(d,e)|\le \tfrac12 t\,22^{-d}
                           \qquad (0\le t\le1/32).              \tag{3}
$$
Use the normalized trace definition to extend the
scalar analytically to $|t|\le1/16$. Eliminate the
positions of the changing leg from the far end, leaving
the entire other leg in each block. The Hermitian part
of a bare diagonal block is at least $6-9/16$. Indeed
the other path costs at least $2-5/16$ and even both
endpoint potentials and a turn cost at most $4/16$ in
the changing path. The two edge blocks each have norm
at most $17/16$. Starting with the last block, each
Schur inverse has norm at most $1/5$ since
$6-9/16-(17/16)^2/5>5$.

Compare a path with one extra far edge by adding its
extra bit as a spectator to the shorter path, keeping
the common physical edges. At the shorter path's last
position the difference in effective diagonals is at
most $2/16+(17/16)^2/5$, since only the far potential
and turn are removed and a tail is added. Thus the
inverse difference is at most $1/64$. Each of the $d$
remaining common steps contracts that difference by
at most $(17/80)^2<1/22$. This holds also for the
normalized terminal trace. Subtract the value at
zero using the Cauchy series bound on the circle
of radius $1/16$ to obtain (3).

## Charging wrong lengths

The zero-read supporting line gives slack
$h(d)=F_n+k(d-n)-F_d$. In addition to
$\Delta_j\le\Delta_{j-1}/12$ for $j\ge1$ from
[the spacing proof](BAND.md#marker-spacing), we have
$\Delta_j\ge8^{-2j-3}$. In fact extending just one
leg from $j$ to $j+1$ increases its scalar resolvent
by at least $x^{-2j-3}$ at $x=4+$ the other leg energy,
since each increment ratio is at least $x^{-2}$.
Average by convexity, using mean $x=8$ in the endpoint
measure. The other leg's extension only increases the gain.
Consequently
$$
 h(d)\ \ge\ \frac{11}{24}
 \begin{cases}
   8^{-2d-3}&d<n,\\
   (d-n)8^{-2n-1}&d>n .
 \end{cases}
$$
For $d<n$ keep just $\Delta_d-k$, using
$k\le(13/24)\Delta_{n-1}$. We also have
$h(d)\ge(11/24)8^{-2n-1}|d-n|$ on both sides by the
smallest positive slack per step.

Summing (3) from a wrong argument $d$ to $n$ costs
at most $(11/21)t\,22^{-\min(d,n)}$. Each tape enters
two junctions. Thus with the new price (2) the total
change of the scalar comparison is bounded by half
the old slack, since
$$
     2^{-2n-9}\le\frac{21}{96}\,8^{-3}(22/64)^{n-1}
                    \qquad(n\ge2).
$$
For a shorter tape use $d\le n-1$ and for a longer
one use the one-step bound at $n-1$. The empty-tape
charge is nonnegative and can be discarded.

The nonscalar part of the normalized inverse has norm
at most $40t^4$ per junction. To see this, hold the
normalized species probabilities fixed and expand the
two legs in a common read variable from zero to $t$.
The marginals are uniform. Each projected heat vector
starts with a turn and a read, so the nonidentity
operator starts at order four by the edge calculation.
The inverse expansion has coefficient norms bounded by
$(10/4)^j/4$ at order $j$, since the pair at zero has
gap four. Subtracting its normalized trace costs at
most another factor two, giving the bound by a geometric
sum for $t\le1/32$.

As in [the explicit cutoff](CUTOFF.md#uniform-spacing-constants)
put $D=\sum|d_i-n|$. There are at most $9D$ edited
junctions and $(3n+1)D$ affected internal edges in
the comparison with a uniform layout. Thus the loss
in the nonscalar comparison is at most
$(361+3n)t^4 D$. This is strictly below the retained
scalar slack $(11/48)8^{-2n-1} D$ for $D>0$ by (1).
For zero or one marker the same lower bound
$-8-(n+6)k-t^4L$ from the cutoff proof holds since the
new reference gain is positive. The uniform trial
energy costs at most $-kL+[40/(n+6)+1]t^4 L$.
Since $[40/(n+6)+2]t^4< k/2$, the same size bound
(2) of that proof suffices.

## Two bits and a larger read

For $n=2$, $t=1/256$, compute the rational slacks
$$
 \frac{f_t(n,n)+k(i+j-2n)/2-f_t(i,j)}{|i-n|+|j-n|}
$$
at $0\le i,j\le5$ except $i=j=n$. On increasing an
argument from $d\ge5$ to $d+1$ the scalar gain increases
by at most $1/(64\cdot22^5)$ by the pre-subtraction
bound in the proof of (3). Thus the minimum of the
finite list and $k/2-1/(64\cdot22^5)$ bounds the slack
per displacement for all pairs. The [fraction check](pricing.py)
finds the smallest at $(3,2)$, about $1.997\cdot10^{-5}$.
Twice the minimum exceeds $(361+3n)t^4$ and the
zero/one-marker inequality holds as well. This proves
selection at the additional point.

## Reproduction

Codex GPT-6, 2026-12-19. No independent review. Run
`python3 pricing.py` with [the requirements](requirements.txt),
about two minutes locally. [Output](pricing.txt).
The program computes the grid and the transfer pivots
in exact arithmetic. For $n\ge14$ it uses the same
certified integer rounding allowance as
[the original transfer check](TRANSFER.md). These
are sufficient choices only. None of the tests gives
a sharp threshold for a change of the physical phase.
