# Resolving the pair term below the first pressure correction

**[Proved.]** Assume the [square-root pressure hypotheses](ROOT_PRESSURE.md)
in the symmetric gas, including the $O(1/Z)$ scaled deficit.
Write $J=\lfloor1/\lambda\rfloor$, $Z=\sqrt B$, $K=\lceil\log B\rceil$.
For the count $N$ in $J$ sites,
$$
                d/(2b\lambda^2)=\mathbb E(N)_2+o(1/Z).           \tag{FP1}
$$
We will also use a sharpened separation of the kinetic energy.
Call a filled edge of [the reserve argument](RESERVE.md)
**outer** when both its sites are at distance greater than
$J/Z^6$ from the remaining particles. Let $D_o$ be the
squared filled differences there per site. Then
$$
                     B D_o/\lambda^3=O(1/Z).                    \tag{FP2}
$$

## Moving the kinetic cutoff

Repeat the proof of [SU1](ROOT_UNIT.md) retaining a small
fixed multiple of $B D_o/\lambda^3$ in place of the old far
term. The unassigned radial intervals use the same
coefficient through radius $J/(10 Z^6)$ and a reduced
coefficient beyond. The extra inverse-coefficient integral
is $O(\log Z)$ and the inner prefixes through $B^6+2$
are disjoint from outer edges. On all other intervals
the same small reservation is allowed by (18). No error
estimate on the original state needs to change. Indeed
already $W_Z+M_3=O(1/Z)$ by [SQ1](ROOT_PRESSURE.md) so
the original outer-average and signed-pair errors are
$O(1/Z)$, with no need to absorb them. Choose a common
smaller absolute high-count coefficient and a sufficiently
large $C_0$ as in SU1. Thus
$$
 Bm/\lambda^3+\beta d/\lambda^2
 \ge \mathbb E f(N)+\kappa B D_o/\lambda^3-O(1/Z).
$$
The dyadic comparison of the expectation of $f$ at a final
size $s\asymp Z$ in SQ1 costs $O(1/Z)$ using the known
$W_Z$ bound. The entropy per site is already $O(\lambda/Z)$.
Subtract the chemical term and use the deficit bound and
the packet lower bound to obtain (FP2).

## Two projections in one unit

Embed in ordinary bosons and purify. In count $n$ write
$p_n$ for the probability. Denote projection onto the Fock
space of the single constant mode by $P$ and onto that of
the piecewise constants by $P_q$, partitioning the unit into
$\lceil Z^{1/4}\rceil$ nearly equal integer pieces. Put
$q=Z^{-1/4}$. For squared errors $\delta_n$ off $P$ and
$\epsilon_n$ off $P_q$, including the count weights, one has
$$
  \sum_n\frac{\delta_n}{1+n}\le C Z^{-3},\qquad
  \sum_n\frac{\epsilon_n}{1+n}\le C q^2 Z^{-3}.                 \tag{FP3}
$$
The first follows from [WT1](WEIGHTED.md). For the second,
bound the error by the occupation orthogonal to all step
modes. Apply the [restricted telescope](RESERVE.md#restricting-the-count-before-telescoping)
on each piece of length $l\asymp qJ$ with weight $1/(1+n)$
for the **whole** unit. There are at most
$C(1+n)J/Z^6$ non-outer edges in a piece, including at its
ends. The sum over all pieces is bounded by
$$
      C q^{-1}\big(l d+l^3 D_o+l^2 (J/Z^6)m\big)
          \le C(\lambda+q^2 Z^{-3}+q Z^{-6}).
$$
This proves (FP3). The gain in the second bound is used
only for the part that varies within a short piece.

## The pair comparison

Take $D=Z^{9/8}$ and $S=\lfloor J/D\rfloor$. Use $Q_S$
for the number of consecutive pairs at separations
$S,\ldots,2S-1$ in the unit, zero on illegal configurations.
The [separation estimate](BOX_PAIRS.md) as used in
[the unit argument](UNIT_BOX.md#the-pair-term) gives
$$
 D\mathbb E Q_S=d/(2b\lambda^2)+o(1/Z).
$$
In fact after dividing its errors by $\lambda^2$ the
short-interval and boundary costs are $O(1/D)$ and the
telescope costs $O(1/\sqrt{DB}+1/(DB))$. Rounding and
exponential tails are negligible.

On the constant-mode part the scaled count $D Q_S$ has
expectation $\mathbb E(N)_2+o(1/Z)$, up to using projected
weights. To see this directly use independent sites at
each $n\le H=\lceil C_0 K\rceil$ as in (FU1). The averaged
error is $O(1/D+H^4/J)$ by the third moment. For $n>H$
use the independent pair upper bound $C n^2$ and
$M_3=\mathbb E[N^3;N>H]=O(1/Z)$, giving $O(M_3/H)$.
The same tail controls weight replacement there and the
low-count replacement costs $O(H^3 Z^{-3})$.

For $P_q-P$ the quadratic cost in $D Q_S$ at count $n$
is at most $C n^2\delta_n/q$. Indeed conditional on piece
occupations the squared amplitudes in the symmetric labelled
representation are uniform within the pieces. Any two
labels have probability at most $C S/(qJ)$ of the required
separation. This bound applies also to vector amplitudes
since the occupation configurations are disjoint. Summing
on $n\le H$ gives $O(q^{-1} H^3 Z^{-3})$. On $n>H$
Hölder gives
$$
 q^{-1}\sum_{n>H} n^2\delta_n
      \le C q^{-1}M_3^{3/4}(Z^{-3})^{1/4}=o(1/Z).
$$

For $1-P_q$ use $Q_S\le n$ and (FP3). The scaled squared
cost on $n\le H$ is $O(D H^2 q^2 Z^{-3})=o(Z^{-2})$.
On the tail it is at most
$$
             C D\sqrt{M_3 q^2 Z^{-3}}=o(1/Z).
$$
Consequently all three squared costs on the tail are
$o(1/Z)$. On the lower counts both error squares are
$o(Z^{-2})$ and the constant part costs $O(1)$. The
triangle inequality in the weighted norm proves (FP1).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
