# Unbounded rank with the original tied hop

**[Proved.]** Keep **exactly** $w=1/4$ in the
[tied signed model](QUANTUM.md), with the no-read spacing
price, $n\ge3$, and the same choice of weak right read
$H\ge0$. At the first data order the interaction rank
modulo one-cell terms is $\Omega(\log n)$ for **all**
sufficiently large $n$. This includes the nine-pair case
with last bits set to zero. No independent variation of
the hop, choice of a transcendental coupling or exceptional
set of tape lengths is needed. This is weaker in growth
than the [generic linear bound](RANK.md). Both estimates
also hold for a dynamical commutator across the marker.

## Arithmetic of the five inverses

Put $X=(n+2)^2/4$, keeping the graph sizes fixed for each
calculation. Write $A_1,A_2,A_4$ for the adjacency matrices
in [(5)](PASSAGE.md). On pulling out positive scalar factors,
the three inverses are
$$
\begin{aligned}
 G_1&=24X[I+X(12I-6A_1)]^{-1},\\
 G_2&=12X[I+X(15I-3A_2)]^{-1},\\
 G_4&=8X[I+X(16I-2A_4)]^{-1}.
\end{aligned}
$$
Indeed $\delta=1/(96 X)$, $m=1/2+3\delta$ and
$f(2)=1/4+2\delta$. Divide the mixed-difference matrix
$M_{ji}$ of [the rank proof](RANK.md#a-matrix-of-responses)
by $(24X)^2(12X)^2(8X)$ and each entry by
$X^{h_{ji}}$ with $h_{ji}=4j+8i+6$. This preserves rank
because the last power factors by row and column.
Call the resulting matrix $P(X)$.

For each entry the rational function $P_{ji}$ is an
integer polynomial divided by an integer polynomial
with constant 1. In fact before division by $X^{h_{ji}}$
use adjugates and multiply the four switch evaluations'
denominators. The Taylor series through degree $h_{ji}-1$
vanishes by the same shortest-walk count. Diagonal stays
use a power of $X$ too, so none occur at the first
nonzero order. Thus the numerator is exactly divisible
by the required monomial.

The integer $B_{ji}=P_{ji}(0)$ counts just those shortest
paths, weighting each ordinary step in the three graphs
by $6,3,2$ respectively. It is independent of $n$ once
the row and column fit. No shortest path leaves the interval
from $-j$ through $i+3$. Equivalently, in (8) take price
ratios $d_0/z_1=3,\ d_0/z_2=3/2$ and multiply $A_{ji}$
by $2^{h_{ji}}(4/81)$ to remove the four external vertex
factors. The polynomial proof (10) used only positivity and
independence from $j$ of these fixed ratios. Hence on
$3\le j\le4k+8$, $1\le i\le k$, this integer matrix has
rank $k$ for $n\ge4k+7$.

## A divisibility estimate for many missing dimensions

Let $b$ be the numerator of $X$ in lowest terms. Every
denominator in $P(X)$ is invertible modulo $b$ after
substitution, since the constant term is 1 and the
denominator of $X$ is coprime to $b$. In the rational
numbers with denominator prime to $b$ we therefore have
$$
                          P(X)=B+bY .
$$
If the actual rank is $r<k$, **every** $k$-row determinant
of $B$ in the indicated rectangle is divisible by
$b^{k-r}$. Expand it by columns as $P(X)-bY$. Choosing
more than $r$ columns from $P(X)$ gives zero, and all
other summands have that factor. Coprime denominators
give ordinary integer divisibility for the determinant.

Choose a nonzero such determinant. At length $h$ there
are $\binom{h+4}4$ splits among the five inverse segments.
In each graph the weighted row sum of moves is at most
16, and the insertions and removals between segments are
partial injections. The switch difference filters the
walks without multiplicity. Thus $B_{ji}\le2^{5h+4}$.
Using $h\le24k+38$ gives
$$
            (k-r)\log_2 b
                \le \log_2(k!)+k(120k+194).                    \tag{11}
$$
For example take $k=\lfloor(\log_2 b)/300\rfloor$.
For sufficiently large $n$ it fits, and (11) forces
$r\ge k/2$. As $b\ge(n+2)^2/4$, the result follows.
The power $k-r$ is important for the logarithmic rate.
## A dynamical rank with the same lower bound

On each tape take a diagonal observable with distinct
values on all active words, for instance a weighted sum
of the bit indicators with successive powers of two.
Call these observables $P_1,P_2$ on adjacent tapes.
For $H=0$ work on the specified fixed-last-bit spaces.
The map on diagonal functions
$$
                  f\longmapsto[f,[K,P_a]]
$$
has kernel exactly the constants. Indeed on any edge
of the [connected graph](QUANTUM.md#connectivity-and-communication)
the matrix element is the edge weight times two differences,
and the observable difference never vanishes.

By the same nested commutator identity as in (7)'s
application, $[\operatorname{ad}_T^3 P_1,P_2]$ is the
tensor product of those two maps applied to the interaction
up to an overall sign. All other sites carry identity.
This is an injection on each diagonal space modulo scalars,
so the ordinary matrix rank of the interaction in those
quotients equals the operator Schmidt rank of the
commutator. In particular (11) and the generic linear
lower bound transfer. The observables may be rescaled
to norm one. Neither the rank nor the arithmetic argument
controls the magnitude of the resulting nonzero components.

## Reproduction

Run `python3 rank.py` and `python3 endpoint.py` with
the standard library in a few seconds. The [integer check](endpoint.py)
uses the first eight columns and contiguous square minors
of [the count](rank.py) with the two limiting price ratios.
For instance it certifies rank at least five for eight bits
and eight for seventeen bits. The [table](endpoint.txt)
uses 1 from strict positivity when this divisibility test
is inconclusive. Its bounds need not be monotone.
These checks concern the exact tied value. The proof of
unbounded growth is analytic. All claims use the fixed-ring
high and weak limits. They do not establish a CFT.
Codex GPT-6, 2026-12-19. No independent review.
