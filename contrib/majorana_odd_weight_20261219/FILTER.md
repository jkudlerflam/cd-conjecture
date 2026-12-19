# A power gain for parity-changing terms at small energy transfer

**[Proved.]** Use the [free spin assumptions](README.md#claim)
with $d_*>16$ transverse zero branches. Let $O_j$ be
translates of a fixed bounded parity-odd local operator.
For a state of $Y$ excitation density $e$ as in the
[odd density theorem](DENSITY.md), suppose the symbol
displacement from $X$ is at most $C u$, and put
$$
    p=u+1/J,\qquad r=\sqrt e+p,\qquad
    0<\eta<\min(1,d_*/16-1).
$$
Take $b$ as in [the frequency rotation](../majorana_even_20261219/FREQUENCY.md)
and $p^{1/50}\le\rho\le 2p^{1/50}$. Then
$$
 {1\over J}\sum_j
 \left|\left\langle b({\rm ad}_X/\rho)O_j\right\rangle\right|
 \le C_\eta\left(
   \rho^\eta r+\rho^{-9} r^{5/4}+\rho^{-20} r^{3/2}
                                +\rho^{-2}r^2\right).           \tag{28}
$$
In particular, when $e=O(p^2)$ this is $O(p^{1+\eta/50})$.
The filter here uses the **old** quadratic chain $X$.
It preserves the spin locality estimates needed for the
second-order scalar. No momentum independence is required.

## Keeping the high packet projections

It suffices to treat one direction from a source parity
to the opposite target parity on a purification. Translate
the state with the interval so the seam is adjacent to
the fixed probe $O$. Write $\psi_j^s,\psi_j^a$ for its
source and target components, with their actual norms.
Mean square norms below use the uniform average over $j$.

Use the retained columns, fixed block ratio $R_0$, cutoff
and vacuum estimate (16) of [the density proof](DENSITY.md)
with exponent $\alpha=1+\eta$. A block starts at mesh
index $L$, with scale $\lambda=L/J$. In both sectors
keep as high blocks the initial sequence in decreasing
order with $\lambda\ge C_0\rho$, taking $C_0$ so large
that every constituent mode has $X$ energy at least
$4\rho$. At small $p$ the smallest such $\lambda$ is
comparable to $\rho$. Let $Q_s,Q_a$ be the respective
products of vacuum projections of all these packets.
They are even. The packet annihilation fields are those
of their **own** positive modes, using the conjugate
column where called for in the overlap proof.

Apply the vacuum argument to the time-evolved states
$e^{-iyX}\psi_j^s,e^{-iyX}\psi_j^a$ at each time $y$.
All the estimates (17) there are unchanged: the translated
mean uses only diagonal $X$ occupations, which are constant
in time. In particular the root mean square of the parts
removed by $1-Q_s$ or $1-Q_a$ is $O(r/\rho)$, by summing
the geometric block bounds. The part with both high
vacua imposed has mean absolute value at most
$$
   C\left(J^{-\alpha}+
        \sum_{\lambda<C_0\rho}\lambda^\alpha
                             \min(1,r/\lambda)\right)
                          \le C r\rho^\eta .
$$
Indeed continue the vacuum telescoping from the next
block, with (16) already in force for all earlier blocks.
Widths are fixed multiples of successive powers of
$R_0$, and $1/J\le\rho$. Integration with the absolute
filter kernel costs only a constant.

Expanding out the two projections costs $O(r^2/\rho^2)$
for the part with both complements. It remains to bound
the single-complement term in each direction. By adjoints
it suffices to treat
$$
    D=(1-Q_a)O,\qquad D_< = b({\rm ad}_X/\rho)D
$$
as a map from source to target. We will use both a small
norm on the source state and a small target probability.

## How local are the high packets?

On each branch a retained normalized packet has scalar
coefficients of size $C/\sqrt L$ and successive differences
at most $C/L^{3/2}$ inside its block in a smooth frame.
Indeed use its eigenvalue at least $\sigma>0$ and the
row norms of the Hilbert matrix and its first difference.
The separable phases in [the mesh sum](README.md#the-opposite-mesh-overlap)
can be taken to vary by $O(1/J)$ per step, with coordinates
based at the seam. Conjugation and multiplication by
smooth branch vectors preserve these estimates. Endpoint
jumps add $O(1/\sqrt L)$ to the total variation. Summation
by parts gives physical amplitudes at distance $x>0$
from the seam at most
$$
                    {C\over\sqrt\lambda\, x}
$$
using the shorter distance on the ring. Thus truncation
to radius $R=\lceil\rho^{-11}\rceil$ has vector error
$O((R\lambda)^{-1/2})$. The radius is $o(J)$ since
$1/J\le p$.

By CAR the same bound holds in norm for each linear
field, hence up to constants for $I-a^\dagger a$.
For truncated fields the latter factors remain contractions:
in one-particle Majorana coordinates the norm of a
linear field is at most a fixed multiple of the Euclidean
norm, and truncating to a subset of real coordinates
is contractive by averaging the automorphism reversing
the omitted coordinates. Their products need no mutual
commutation after truncation. Telescoping the bounded
number per block costs $O((R\rho)^{-1/2})=O(\rho^5)$
for the whole projection.
Each truncated even polynomial is a local spin operator
on the arc across the seam in the **target sector**.
When a pair of fields crosses the seam, the long string
is replaced using that fixed spin parity. This is the
twisted CAR representation on the short arc. It preserves
the norm of the even algebra because both arc parities
are possible in the full target sector. Extend the local
polynomial on spins and multiply on the right by $O$.
The extension need agree only as a map out of the specified
source sector. Applying the low filter to it gives a
uniformly bounded odd spin approximation to $D_<$ within
$O(\rho^5)$ on that sector, supported within radius $2R$.
Here truncate the Fourier integral to $|y|\le\rho^{-2}$
and use [the local propagation estimate](../majorana_even_20261219/FREQUENCY.md#local-estimates)
there. The discarded kernel mass decays faster than any
power of $\rho$, and the initial support factor $O(R)$
is absorbed by the exponential outside the larger ball.

## The norm on the source state

On a physical $X$ minimum of the source parity, $D_<$
is zero. The source energy is within $C/J$ of the
target unrestricted sea energy by the mesh comparison
and the transverse parity correction. Every vector in
the range of $1-Q_a$ has at least one excitation among
modes of energies at least $4\rho$. In fact all selected
annihilation packets use only those modes and the
complement of their joint vacuum lies in the complement
of the entire high-mode vacuum. This latter space is
invariant under $X$. The filter therefore kills all
these transitions for small $p$.

Apply the [local probe estimate (11)](../majorana_even_20261219/SEA.md)
to the squared modulus of the local approximation in
the source parity. Compare the actual state to a
translation eigenstate at that parity minimum. The
latter has $X$ excitation density in number units
$O(1/J)$ by the mode count. For the former the weighted
number density is $O(r)$ by the [sea comparison](../majorana_even_20261219/README.md#changing-the-sea),
also for a general symbol displacement of size $O(u)$.
For an unnormalized sector apply (11) after normalization
and multiply by its weight. Taking square roots gives
$$
 \left({1\over J}\sum_j\|D_<\psi_j^s\|^2\right)^{1/2}
     \le C\left(\rho^5+R^{1/2}r^{1/4}+R^{3/2}J^{-1/2}\right).
                                                               \tag{29}
$$
In particular only the vector error of the truncation is
charged on each of the two states.

## Capturing the target over all filter times

The high packet projection need not commute with $X$.
In the target sector, in each high block and branch
partition its indices into bins with sizes comparable
to $J\rho^5$. Use normalized flat scalar coefficients
on each bin in the smooth mode frame. They form an
orthonormal family over the selected blocks and branches.
Let $P_f$ project onto the complement of this family's
vacuum. Then
$$
    \left({1\over J}\sum_j\|P_f\psi_j^a\|^2\right)^{1/2}
                          \le C r \rho^{-3}.                    \tag{30}
$$
Indeed every bin in a block at $\lambda$ has mean
occupation at most $C r^2/(\lambda \rho^5)$ by the
proof of (17) with coefficient bound $C/\sqrt{J\rho^5}$.
To sum without paying for all bins, use their disjoint
supports on that branch. The sum of the original positive
mode occupations on the entire block is bounded by
$C J r^2/\lambda$: projection onto positive $Y$ energies
above $c\lambda$ costs $CJe/\lambda$, and the error
per mode is $O(u^2/\lambda^2)$ in squared norm on
$O(J\lambda)$ modes. Translation averaging weights
this sum by at most $C/(J\rho^5)$. Sum over the geometric
scales to get (30). The same counting argument handles
each orientation and bounded branch multiplicities.

Insert $P_f$ on the left of $D_<$ in the matrix element.
Cauchy-Schwarz with (29)–(30) bounds this part by
$$
 C r\rho^{-3}\left(\rho^5+\rho^{-11/2}r^{1/4}
                                    +\rho^{-33/2}r^{1/2}\right).
$$
For the complementary part insert $I-P_f$ **before**
integrating over time. On $|y|\le\rho^{-2}$ the evolved
packet coefficients, projected off the bin span, are
bounded by $C\rho^3/\sqrt L$ individually. Indeed their
oscillation inside a bin is at most
$C\rho^5(1/\lambda+|y|)/\sqrt L$ by the variation
bound and smooth dispersion. The bin projection just
subtracts the mean. The component in the span annihilates
the bin vacuum. The perpendicular annihilator commutes
with that vacuum projection and has mean squared norm
on the target state at most $C\rho^6 r^2/\lambda^2$ by
the same translated occupation estimate. Summing the
root bounds over blocks costs $C\rho^2 r$ for the
removed part on the bin vacuum. On the discarded time tail
one may use the original bound $C r/\rho$ and (30) by
the triangle inequality. Rapid decay absorbs these
factors. This proves (28) after adding the two directions
and using $1/J\le r$ in (29).

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
