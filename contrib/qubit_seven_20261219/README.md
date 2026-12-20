# Five-state bonds on seven consecutive qubits

The [shorter versions](SHORT.md) use six qubits for four states
and five for three states. A [uniform comparison](LOCAL.md)
controls the unrestricted free energy and low levels for all
three sizes, using a weighted penalty at seven sites.
[Physical entropy and pressure](MATCHING.md) transfer in
simultaneous limits, giving logarithmic coefficient $n/6$
on seven-site interactions and [$13/3$ in a six-site
example](THIRTEEN.md). A [six-site alignment](LOCK.md) enforces
the five-state word space with two reversible pairs. A
[change of one bit](SHARED.md) combines the two large penalties.

## Claim and status

**[Proved, computer-assisted.]** Let $h$ be any Hermitian
nearest-neighbour bond on five states. On a qubit ring of $5N$
sites, $N\ge 5$, sum the **same seven-site Hermitian term**
at every site. With the coefficients below, as $U\to\infty$
at fixed $N,h$ the whole bounded spectrum tends to five copies
of the spectrum of $\sum_{j=1}^N h_{j,j+1}$. Errors in the
eigenvalues are $O_{N,h}(U^{-1/2})$. The spectral subspace
converges to the five translated encodings of all $5^N$ parent
states. Every other eigenvalue diverges positively.

In particular apply this first to the [recorded five-state
chain](../d5_recorded_20261219/README.md), then take its own
limits as specified there for fixed even $n\ge2$ on sufficiently
long compatible rings. This gives **leading free Virasoro
$c_L=c_R=n/2$** on qubits with support on seven consecutive
sites. There are $5(n+6)$ qubits per selected cell. The
additional five origins are frozen, with no new propagating
mode. This leaves open the nearest-neighbour qubit problem,
the interacting central charge and a fixed-coupling limit
for this simulation. The [exact eight-site compiler](../qubit_eight_20261218/README.md)
has stronger spectral guarantees. Here the code can leak
into virtual states, so the [lower bound for invariant
codewords](../qubit_range_shrink_20261211/lowerbound/README.md)
does not apply.

## Qubit specification

Use the ordered data alphabet
$$
     \mathcal D=(000,001,100,101,110)
$$
and append 01 to each datum to form a five-qubit word.
Write $Q$ for the cyclic count of 01111, and $P$ for the
cyclic count of seven-bit strings absent from all word
concatenations at all phases. Every other operator below
is a seven-qubit local matrix extended by zero outside the
specified rows and columns. Write $\Sigma$ for the sum
over translations. Use the two ordered input lists
$$
 \mathcal L=\{x\,01\,p\},\qquad \mathcal R=\{s\,01\,y\}
$$
in lexicographic order, with $x,y\in\mathcal D$, $p$ a
two-bit prefix and $s$ a two-bit suffix of any datum.
They contain 15 strings each. Use the ordered middle list
$$
 \mathcal M=(001111,011110,011111,101111,
           111100,111110,111111,111101).
$$
All eight strings have central bits 11 and contain 1111.
Use zero-based list indices.

* $A$ maps $\mathcal L$ to $a\mathcal M$ with $a$ a single
  bit. Give amplitude one to precisely the 19 triples
  (input index, $a$, middle index) in FIXED in
  [seven.py](seven.py), zero otherwise.
* $B$ maps $\mathcal R$ to $\mathcal M f$, $f$ a bit, with
  arbitrary complex entries. Exclude the last middle
  string when $f=1$. The resulting output list has
  15 strings, ordered by $f$ then by middle index.
* $L,R$ are arbitrary complex matrices on $\mathcal L,\mathcal R$
  respectively. Define $V=A-B$ and
  $F=A^\dagger A+B^\dagger B+L+R+L^\dagger+R^\dagger$.
  All products in $F$ are on one seven-site window.

Take
$$
 H(U)= U Q+\sqrt U\,[P+\Sigma(V+V^\dagger)]+\Sigma F.       \tag{1}
$$
The three free 15 by 15 matrices are computed by linear
equations below, with $U$ the only new scale after fixing
$h$. In a literal seven-qubit matrix-unit expansion,
padding $Q$ on the right, there are at most 103 diagonal
entries and 454 reversible pairs. The latter count is
$19+225+2\binom{15}{2}$. These are substantial costs.
The high counts and virtual matrix elements grow
relative to the bounded data scale. For example an
isolated cluster of four consecutive ones in a sea
of zeros costs $U+O(\sqrt U)$ relative to all zeros
in diagonal energy, while the first fixed emission
changes 0000100 to 0011110 at order $\sqrt U$.
The distinct scales are physical even after discarding
identity shifts, telescoping terms and a common scale.

## All sectors of the two penalties

Every legal six-bit factor determines its phase.
The five phase sets have sizes $10,9,10,5,5$ with union
size 39 by [enumeration](check.py). Hence consecutive
legal seven-bit factors have consistent phases by their
six-bit overlap. Every aligned whole word is then legal.
This proves the zero set of $P$ is exactly the five
disjoint translates. The two input lists appear on those
strings only at the starts of $x\,01\,y$ and one site
later respectively. No legal string contains 1111.

Let $E$ project on $Q=0$. This allows all strings
without 1111 and the all-ones ring. Each forward emission
in (1) creates 1111 and cannot make an all-ones ring
from an input without 1111, since at least four
consecutive bits are untouched. It also kills the
all-ones input. Thus $E\Sigma V E=0$ including the
exceptional ring. On the complementary space $Q\ge1$.
For bounded spectral parameter the complementary
block of $H(U)$ after division by $U$ has inverse
$Q^{-1}+O_{N,h}(U^{-1/2})$. Consequently the Schur
operator on $E$ has, before spectral subtraction, the form
$$
 \sqrt U\,P|_E+
 E\big[\Sigma F-\Sigma(V+V^\dagger) Q^+
                    \Sigma(V+V^\dagger)\big]E
                   +O_{N,h}(U^{-1/2}).                         \tag{2}
$$
Here $Q^+$ vanishes on $E$ and $P$ is diagonal.
The positive part of $P|_E$ costs at least one in
its own units. Eliminating it gives just compression
of the bounded term to legal strings within the stated
error. Inertia at bounded thresholds gives all bounded
eigenvalues with multiplicity and excludes any escaping
negative levels. Both eliminated components are
$O_{N,h}(U^{-1/2})$ by the block equations. This proves
the subspace statement.

## Why the whole return is local

On a legal string only forward emissions act. Group the
two windows of an aligned eight-bit segment $x\,01\,y$.
The left window omits the last bit $f$ of $y$. The right
one omits the first bit $a$ of $x$. Their outputs are of
the form $a'\,m\,f'$ with $m\in\mathcal M$. For the last
middle string, $f'=0$ always. Indeed its sole fixed
emission is from left input 5 with prefix 11, which
forces the original $y=110$. The variable emission
obeys the same condition by construction.

Each output has $Q=1$. Indeed there is already a run
of at least four ones in the six middle bits. The preceding
separator ends in 01 and the following separator begins
with 0. Between these two zeros there are just nine sites
including the one from the preceding separator. Two
separate runs of length at least four would therefore
require 111101111, whose middle six sites do not contain
1111. The [integer check](check.py) also tests all
30 outputs with each of 25 choices for the exterior
words, including the separator immediately after $y$.
The restriction on the last middle string just saves
matrix entries.

Different links in one alignment have disjoint image
sets since exactly one separator changes from 01 to
11 and all others stay fixed. Outputs from different
alignments cannot coincide either. If the two eight-bit
segments were disjoint, the 1111 inside the first would
appear in the unchanged part of another legal input.
If they overlap, the unchanged part has length at least
$5N-15\ge10$, determining the phase as before.

Thus (2) subtracts the compressed square of
$A\otimes I-I\otimes B$ on each segment independently.
The two separate squares cancel exactly against $F$.
Write $J$ for the isometry from a pair of data labels
to $x\,01\,y$. The remaining pair operator is $C+C^\dagger$
where
$$
 C=J^\dagger\left[L\otimes I+I\otimes R+
                   (A^\dagger\otimes I)(I\otimes B)\right]J.     \tag{3}
$$
Compression to the code at the last step is important.
An arbitrary seven-site matrix on one input list can
also produce strings outside the code.

## Exact surjectivity

Equation (3) has 675 complex input coordinates and
integer real coefficients. For row $u=x\,01\,y$ and
column $v=w\,01\,z$, use $u_-,v_-$ for deleting the
last bit, $u_+,v_+$ for deleting the first bit.
Then
$$
 C_{uv}=[y_3=z_3] L_{u_-,v_-}
       +[x_1=w_1] R_{u_+,v_+}
       +\sum_m A_{w_1m,u_-}\,B_{m y_3,v_+}.
$$
Here subscripts 1 and 3 denote the first and last
bit of a datum. Use zero for absent entries. This is
the row rule in [the compiler](seven.py).

For real input coordinates form the 325 rows of the
lower triangle of $C+C^t$, dividing each diagonal
row by two. Over the field of two elements these have
325 pivots by the [bit elimination](check.py).
The 300 strictly lower rows of $C-C^t$ reduce to
the same off-diagonal rows there. Both systems have
full row rank over the reals since a nonzero minor
modulo two is nonzero over the integers. Solve them
separately for the real symmetric and imaginary
antisymmetric parts of $h$, applying the same diagonal
rescaling on the target if used. This realizes every
Hermitian $h$, including arbitrary site fields assigned
to a bond.

## Reproduction and review

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 check.py` for the proof checks with the
standard library in under one second. Add `--literal`
with NumPy to reconstruct a dense complex test bond
from the resulting 128 by 128 physical matrices in
under one second here. [Output](checks.txt).
The function `compile_bond(h)` uses a numerical
least-squares solution to the proved linear equations
and returns the three local matrices in descending
powers of $\sqrt U$. The rank proof uses no tolerance.
