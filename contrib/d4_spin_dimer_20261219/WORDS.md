# Enforcing both guards while keeping free carriers

**[Proved, uniform first-return gap and fixed-ring
compression.]** On the four physical states $0,1,A,B$
use the following one-site-invariant nearest-neighbour
interaction in the [tile notation](TILES.md#bond).
$$
 \begin{aligned}
 H={}&U(N_{AA}+N_{BA}+N_{BB})\\
    &+\sqrt{UM}\,[T(B1,AA)+T(B1,BA)+T(1A,BB)]\\
    &+M(2N_{B1}+N_{1A})+K .                                    \tag{8}
 \end{aligned}
$$
On each fixed ring $L\ge7$ take $U\to\infty$ and then
$M\to\infty$ with any fixed Hermitian bond sum $K$.
The entire surviving word space avoids exactly the
following list of local tests, with all their consequences:
$$
                       AA,BA,BB,\qquad AB1,1AB,B1A .
$$
Thus every dimer is $0AB0$, possibly with a shared guard.
An isolated carrier can be either species. In particular
the large single-carrier price of [the disjoint
tile result](TILES.md) is unnecessary to fix the adjacent
bit values. The changed source also changes the allowed
short gaps between carriers. Before $K$ the bond has
three reversible pairs, five diagonal entries and one
real scale ratio. The conditional difference of diagonal
bond energies $AA+11-A1-1A$ is $U-M$. Its magnitude
relative to the $B1,AA$ transition is
$|U-M|/\sqrt{UM}$, independent of shifts, telescoping
and common scale.

## Proof

Work on regular words avoiding the three forbidden pairs.
Use the [preimage slots](TILES.md#proof) at each high
word. Each high slot still has at most one preimage,
since the three targets are distinct. The explicit
counterterm is the exact same-bond square. With $d$
charged bonds, the first-return form in units $M$ is
the sum over high words of
$$
              \frac1d\sum_{i<j}|a_i-a_j|^2
$$
for slot amplitudes $a_i$, setting them to zero for
missing preimages. Any high word reached has $d\le3$,
since only three bonds can be affected. Let $R$ be
this form on the regular space, and write
$Q=N_{B1A}$ and $D=N_{AB1}+N_{1AB}$.

1. Each $B1A$ has an image $BAA$. Its BA slot recovers
   the input and its AA slot would give $BB1$, irregular.
   The selected squared differences total $\langle Q\rangle$.
2. Every $AB1$ produces $AAA$ via the last pair. The
   other AA slot gives $B1A$ or is absent. Similarly
   each $1AB$ produces $BBB$, with other slot $B1A$
   or absent. Let $S$ be the sum of these squared
   differences. Each other amplitude is used at most
   twice per $B1A$ occurrence. Therefore
   $\langle D\rangle\le2S+4\langle Q\rangle$.
3. These selected pairs of slots are distinct. Each
   identifies the high word, the triple position and
   the specified inverse for its original input. Thus
   $3\langle R\rangle\ge S+\langle Q\rangle$.

Conversely, the AA emission at $B1$ can have an extra
charge only in $AB1$ or $B1A$. The BA emission can have
one only in $B1A$. The BB emission at $1A$ requires
$B1A$ or $1AB$ for an extra charge. Only such slots can
contribute to the variance, which is at most their
squared norm sum. We obtain the form bounds
$$
                    (D+Q)/15\ \le R\ \le 3(D+Q).
$$
This proves the exact kernel and a first-return gap of
at least $1/15$ independent of the length. Fixed-length
spectral reduction now follows by the same two complement
inversions as for (6). In particular there is no hidden
superposition of wrong-guard words in the surviving
space.

## A carrier moving in the guarded intervals

As one choice of $K$ take
$$
    -h\,[T(A0,0B)+T(A1,1B)]-r\sum_i X_{C,i}
$$
with carrier Pauli X extended by zero. Scalar dimer
and carrier prices can be added. In compression each
move preserves **every** $AB$ position. A dimer cannot
hop since the left exterior would require a B at its
first site or the right exterior an A at its second.
Either single-site flip on it is forbidden. A hop
creating adjacent carriers would make $BC$ or $CA$
with $C\in\{A,B\}$, both excluded. A flip of an
isolated carrier does not form a dimer.

Between two distinct guard sites, a single carrier
and $n$ free bits consequently have a two-state path
at positions $0,\ldots,n$, with edges
$$
       B_0,\ A_0,\ B_1,\ A_1,\ldots,\ B_n,\ A_n
$$
of strengths $-r,-h,-r,\ldots,-r$. Here subscripts
are positions. All bit strings are carried unchanged.
The tests against an adjacent dimer see 0. Hopping
through a guard would form a triple. At $r=h>0$
the price-free ground energy is therefore
$-2h\cos(\pi/(2n+3))$, by the sine eigenvectors of
the open path. This is a sector computation. Multiple
heads and the uniform bit sector have not been excluded
from ground-state competition.

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 words.py` with the standard
library in about two seconds. The [cyclic check](words.py)
rebuilds all high-word equalities through length ten,
compares the resulting full kernel to the local tests,
then checks every compressed hopping and rotation entry
for preservation of all dimer positions. [Output](words.txt).
