# Four-state dimers with an internal spin and a conditional head exchange

**[Proved, unrestricted finite-ring high limit.]** A one-site
translation-invariant nearest-neighbour interaction on four
physical letters has two bit letters and two carrier letters.
Both carriers are free in isolation. Each adjacent carrier
pair also has two allowed states, while no triple survives.
One virtual emission gives a positive contact between a
dimer and an isolated carrier across a bit. Its off-diagonal
part exchanges their locations while retaining a coherent
superposition of the two arrangements in its kernel.
A single bit between two dimers has a separate exact price.
All other placements give zero at this order.

This is a candidate constraint for the small-alphabet
problem. Here the dimer itself carries a spin. See also
the [fixed BA construction](../d4_guarded_dimer_20261219/README.md). The calculation does not
yet select spacing, emit a correlated pair or establish
a central charge.

## Four-letter bond

Let $D=\{0,1\}$ and $C=\{A,B\}$. On $CC$ put
$P=(1-Z\otimes X)/2$ with the ordinary carrier Pauli
matrices in $A,B$ order. Extend by zero. For any fixed
linear map $F:D\to C$ put $V=P(I_C\otimes F)$ on $CD$
and zero elsewhere. On every bond take
$$
         U P+\sqrt{UM}\,(V+V^\dagger)+M V^\dagger V+K,             \tag{1}
$$
where $M>0$, $K$ is any fixed Hermitian bond, $L\ge7$
and $U\to\infty$ first. Products in this specification
are on a single bond. With $F=I$ identifying the two
alphabets, before adding $K$ there are 12 reversible
matrix-unit pairs and eight diagonal entries, and one
free ratio $U/M$. The difference of the conditional
$X$ matrix elements for first letter A versus B has
magnitude $U$ on $CC$ and $M$ on $CD$. Each difference
is unaffected by a constant or a telescoping bond shift.
The ratio remains large after removing a common scale.

Write $L_i=Z_i X_{i+1}$ on a carrier run and
$P_i=(1-L_i)/2$ with positions numbered from one.
The high space of zero cost permits each pair in
$\operatorname{span}\{A+,B-\}$ with signs in the X basis.
Adjacent $L_i$ anticommute, so on a triple
$P_i+P_{i+1}\ge 1-1/\sqrt2$. All low words therefore
consist of bits, single carriers and these dimers,
with tensor factors on disjoint runs.

## The complete order-one return

Compress $K$ to these words. Add the following positive
forms multiplied by $M$. Sum over translates with the
displayed carrier runs maximal, so the two exterior
neighbours of each displayed string are bits.
An insertion $F_j$ moves bit $j$ to carrier coordinates.

* On $C\,D\,CC$ and $CC\,D\,C$ together, use amplitudes
  $u,v$ in that order, respecting the allowed dimer labels.
  The contribution is
  $$
              \tfrac14\|P_1 F_2 u + L_2 P_3 F_3 v\|^2.            \tag{2}
  $$
  For $F=I$ the operator on this 16-dimensional sum has
  rank four. Neither side of the exchange is absent.
* On $CC\,D\,CC$ the contribution is
  $$
                          \tfrac{2}{11}\|F_3 v\|^2 .              \tag{3}
  $$

For example $F=I$ prices every bit choice in (3).
A rank-one $F$ can instead price just one bit direction.
Two separated single carriers across a bit have zero
cost even when the bit has that direction.

## Proof including shifted inverses

A forward insertion turns a bit with a carrier on its
left into a carrier and places the preceding bond in
the range of $P$. No inverse insertion can leave the
high kernel, since $V^\dagger$ kills it. The high
sum preserves all carrier locations. On the emitted
run let $G=(\sum P_i)^+$ be its pseudoinverse. All
other runs remain in their allowed states. Only a
bond on the emitted run can erase it. Before insertion
the left length is one or two, and the right length
is zero, one or two. Thus it suffices to consider
runs of lengths two through five. A run cannot cover
the ring. The bit outside each end is unchanged even
when the insertion shifts on return.

Group amplitudes by the same post-insertion run and
exterior data. If $b_i$ is the injected vector on
bond $i$, its contribution after division by $M$ is
$$
          \sum_i\|b_i\|^2-
           \left\langle\sum_i b_i,G\sum_i b_i\right\rangle .
                                                                  \tag{4}
$$
The first term is the single-bond counterterm. The
second follows from the Schur complement at order
one. On each fixed ring the complement inverse has
error $O_L(U^{-3/2})$ before multiplying by the two
sources, by the uniform high gap and bounded remaining
parameters. Hence the lowest levels through the full
kernel dimension have errors $O_L(U^{-1/2})$.

On two sites (4) vanishes. On three, the two projection
ranges sum directly to the full space, by their ranks
and the gap. Thus the sum map $A$ from the external
direct sum of the ranges is invertible with
$AA^\dagger=\sum P_i$, and $A^\dagger G A=I$.
This proves cancellation there, even when different
preimages occur.

On four carriers decompose by $L_1 L_3$. The first
source $P_1 F_2 u$ is entirely in the minus sector
since $L_3=+1$ before insertion. The other is
$P_2 F_3 v$ with $L_1=+1$ on $F_3 v$. In the plus
sector $P_1=P_3$ so the high sum is $2P_1+P_2$.
Here $P_2 G P_2=P_2$ by the invertible sum argument
using the first range weighted by $\sqrt 2$. Thus
this sector cancels. In the minus sector $P_1+P_3=I$
and $G=I-P_2/2$. The two diagonal remainders are
$\|P_1 F_2 u\|^2/4$ and $\|P_3 F_3 v\|^2/4$,
because $L_2$ flips both end signs. The mixed matrix
from (4) is $-P_1 P_2/2$ between opposite end
orientations, or $P_1 L_2 P_3/4$ there. This proves
(2). Both summands for $F=I$ fill the same four-dimensional
joint sign space $(-,+)$.

For five sites only one insertion occurs. The vector
$w=F_3 v$ has $L_1=L_4=+1$. The span of
$L_2^a L_3^b w$, $a,b=0,1$, has orthogonal sign
sectors of equal norm. In that order of generators
the four $L_i$ act as
$$
        Z\otimes I,\quad X\otimes I,\quad
        Z\otimes X,\quad I\otimes Z .
$$
In $00,01,10,11$ order the high inverse on these
coordinates is
$$
 \frac1{33}\begin{pmatrix}
 44&11&11&0\\11&20&2&3\\11&2&20&-3\\0&3&-3&12
 \end{pmatrix}.
$$
The source is $P_2 w$, giving
$\langle00|(P_2-P_2 G P_2)|00\rangle=2/11$.
This proves (3) for all exterior and internal amplitudes.

## Verification

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 local.py` here with NumPy in under
a second. The [matrix check](local.py) compares (4)
with the entire proposed operator on all preimages
for $F$ identity, a rank-one projector and a complex
matrix. [Output](local.txt).

The [guarded equal-hop example](GUARD.md) has stationary
tiles and both endpoint turns. A terminal-algebra calculation
shows why that choice loses the interior read directions.

A [rank-one allowed dimer](UNEQUAL.md) gives a different
constraint, with stationary guards also for unequal
hops. It imposes one bit direction between any two
carriers separated by a single bit.

For that same two-source class, [a local
obstruction](CONFLICT.md) prevents imposing both
guard values and freezing the tile at once.

On another bond, [three reversible transitions](TILES.md)
impose disjoint $0AB0$ tiles with arbitrary intervening bits
through unrestricted fixed-ring limits.

A [third high transition](WORDS.md) enforces both guard
values even with isolated carriers present. The first
return has a uniform gap and the compressed walk can
preserve all dimer positions.

A [virtual two-state carrier](SPACING.md) then selects
arbitrary spacings and $n$ free bits in period $n+6$,
on unrestricted fixed rings. The final margin is
inverse cubic and the bit dynamics is still open.
