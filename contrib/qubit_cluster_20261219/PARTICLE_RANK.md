# A kinetic bound from the ordered particle labels

**[Proved.]** Use $u=u_c-\lambda/B$, $Z=\sqrt B$ and
the constants in [the per-particle estimate](PARTICLE_UNIT.md).
For a normalized compact packet of $N$ particles on the
line put
$$
 \mathcal B_N=\frac B{N\lambda^2}
           (\mathcal M-(\lambda/B)\mathcal D),\qquad y_i=i/Z .
$$
Assume $\mathcal B_N\le C$ and $N/Z$ stays in a compact
subset of $(0,\infty)$. Let $\xi$ be any real $C^2$
function on $[0,N/Z]$ with uniformly bounded $C^2$ norm.
Then
$$
 \mathcal B_N\ge
   -\frac1N\sum_{i=1}^N
      \left[h\xi(y_i)^2+
            \frac{(2b+h\xi'(y_i))_+^2}{4C_3}\right]-o(1).      \tag{PR1}
$$
No boundary values of $\xi$ are required. The point of
using rank is that moving one particle in its insertion
interval leaves the rank fixed. This gives a derivative
of the test field against the **pair** cost.

## Testing differences on retained edges

Repeat the packet in periods of length $L$ with padding
larger than $10 Z^2 J$, average over translations and
use [PS6](PARTICLE_SPLIT.md#a-coarser-bound-without-the-optimality-assumption)
with dyadic $s\asymp Z^{1/4}$. A tiling average below
means a uniform integer shift of the tiling. Thus
$\mathcal E/r=\mathcal B_N$ with $r=N/(L\lambda)$, and
$(L/(sJ))$ times the expected value of any nonempty
cell test equals the tiling-averaged sum over the
packet. Indeed the padding separates all cells meeting
different copies. All local comparisons can be computed
on a single copy with zero extension. In the filled
gradient ratio, a neighbour in another copy changes the
profile by an exponentially small amount in the padding.
The assignment to a high-count unit only depends on the
two neighbours being in that same unit.

Write
$$
   U_i=\Pr(x_{i+1}-x_i=3)/\omega_2^2\quad(1\le i<N),
                     \qquad U_0=U_N=0 .
$$
The [tagged identity (7)](CONTACT.md) against
$\xi_i=\xi(y_i)$ gives
$$
  2\sum_i\xi_i\operatorname{Re}\langle c_i,z_i\rangle
   =\sum_{i<N}(\xi_i-\xi_{i+1})U_i
                          +O(\sqrt{\mathcal M\sum U_i}).
$$
Here $c_i$ is the arithmetic mean across a tagged edge
and $z_i$ the residual of (7), including all backgrounds.
The positive term in that identity is the **right**
contact of the tag. By (7), (15) and the energy hypothesis
$\mathcal M=O(N\lambda^2/B)$, $\mathcal D+\sum U_i=O(N\lambda)$.
In particular the error is $o(N\lambda/Z)$.

The same equality through $o(N\lambda/Z)$ holds with the
left side restricted to retained outer edges and with
$z_i$ there replaced by the filled first difference.
To check the omission, the total squared means on
non-outer edges are $o(N)$. Within $T$ steps of an
insertion end they cost at most
$C(T\sum U_i+T^2\mathcal M)$ by telescoping (7)
from that end, using the closer end for short intervals.
Take $T=\lceil J/Z^6\rceil+4$. On the assigned high-count
intervals the squared means cost at most the mass of
tags in units of count above $H$, which after tiling
average is $O(N/H^2)$ by the third moment. Apply
Cauchy-Schwarz with $\sum\|z_i\|^2=O(\mathcal M)$.
On the remaining edges the profile differences and end
subtractions have exponentially small squared cost using
(6). The same estimates include the two exterior tags.

Complete the square on these retained gradients against
$(\lambda/Z)\xi_i c_i$. Since $\sum\|c_i\|^2$ for each
fixed tag over its backgrounds and edges is at most one,
the kinetic term satisfies
$$
 \frac{h W_*}r\ge -\frac hN\sum_i\xi_i^2
          -\frac h{N\lambda}\sum_{i<N}\xi'(y_i) U_i-o(1).       \tag{PR2}
$$
Here the first-order Taylor error uses the bound on
$\sum U_i$. The tiling average in $W_*$ is understood.

## A pair estimate with a rank weight

For any uniformly bounded Lipschitz $g$ on this rank
interval one has
$$
 \frac1{N\lambda}\sum_{i<N} g(y_i)U_i
    =\frac1N\mathbb E\sum_{\rm cells}
           \frac{j-1}{s}\sum_{i\ {\rm in\ cell}} g(y_i)+o(1),   \tag{PR3}
$$
where $j$ is the individual cell count on $sJ$ sites.
The right side uses the packet and tiling average.
Here is a direct verification with uniform errors.

Take $D=Z^{1/3}$, $T'=\lfloor J/D\rfloor$. Let $Q_g$
sum $g(y_i)$ on consecutive pairs at separations from
$T'$ to $2T'-1$ inside a cell. The proof of
[BP2](BOX_PAIRS.md) with tag $i+1$ works multiplied
by $g(y_i)$, since this weight is fixed throughout
an insertion. Thus the left side of (PR3) equals
$(D/N)\mathbb E\sum Q_g+o(1)$. Indeed for comparison
with the weighted end sum the absolute errors
after division by $N\lambda$ are
$O(1/D+1/\sqrt{DB})$ and exponentially small terms,
times $\|g\|_\infty$. A pair crossing a cell boundary
is lost with probability $O(1/(sD))$ in the tiling
average. Its total cost is controlled by the same
estimate with weight one.

Project onto each cell's constant mode at fixed count,
keeping the exterior. The exterior determines the rank
of the first particle if present by the number to its
left. Write $p_j$ and $\delta_j$ for the cell count
probabilities and squared projection errors, with cell
index suppressed. In sums below include every cell and
the tiling average. Then
$$
  \sum j^3p_j\le C s^2 N,\qquad
  \sum\delta_j\le C N(s^2/B+\lambda).
$$
The first follows from Jensen on the units, the second
from (SW1) applied to a cell, as in the proof of (PS1).
On the error vectors alone the absolute test with weight
$D/N$ costs at most
$$
   C(D/N)\sum j\delta_j\le C D s\sqrt{s^2/B+\lambda}=o(1)
$$
by Cauchy-Schwarz with $\sum j^2p_j\le C s N$ (the
looser bound $C s^2 N$ also suffices). Extend the test
by zero on illegal cell configurations.

On the projected part use independent uniform sites.
For weight one at count $j$, the mean times $D$ is
$$
   \frac{(j)_2}s\left(1+
        O\left(\frac{1+j}{sD}+\frac{j^2}{sJ}+\frac D J\right)\right).
$$
This follows by the ordered pair count as in (FU1),
with boundary and intervening particles in the first
error. The errors divided by $N$ sum to $o(1)$ by
the moment bounds and $j\le N=O(Z)$. Hence cross
terms with the error vectors are $o(1)$ as well.
Within a cell $g$ differs from its mean over the $j$
labels by at most $C j/Z$. The corresponding error
on the projected part after normalization is
$O(s/Z)$, again by the third moment. That mean weight
is fixed by the exterior and count. Restoring the full
weights in the resulting expression costs at most
$$
      \frac{C}{s N}\sum j^2\delta_j
           \le C s^{1/3}(s^2/B+\lambda)^{1/3}=o(1)
$$
by Hölder. This proves (PR3).

## Scalar minimization

Insert (PR2) and (PR3) into (PS6) divided by $r$.
The $f_s$ term becomes the tiling-averaged sum of
$f_s(j)/N$ up to a factor $J\lambda=1+O(\lambda)$,
harmless by the third moment. Charge each of the
$j$ particles its equal share. With $x=j/s$, (PS5)
bounds each resulting share before division by $N$ by
$$
      f_s(j)/j-h\xi'(y_i)(j-1)/s
          \ge C_3 x^2-(2b+h\xi'(y_i))x-o(1)
$$
at bounded $x$. At large $x$ one only needs that the
left side is nonnegative, which follows from the
[large-mean binomial estimate](SPLIT_BOX.md#evaluation-at-the-last-scale)
by taking its density cutoff sufficiently large compared
with $\|\xi'\|_\infty$. Indeed the truncated cubic
contribution to $f_s(j)/j$ is at least
$c x\min(x,K)$ there. Minimize the quadratic over
$x\ge0$ to get (PR1).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
