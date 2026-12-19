# Range eight for both sparse wall families

**[Proved, lower bound computer-assisted]** In the
[exact invariant-word class](README.md) the
[seven-state trimer](../d7_wall_compression_20261207/trimer.py)
and the [eight-state wall bond](../d8_wall_band_20261204/bond.py)
both have optimal qubit range **eight**. The result includes the real
and chiral members. This resolves the [fixed-bond question](../qubit_range_shrink_20261211/families/README.md)
under the nondegeneracies below. No gap is assumed for the lower
bound. The construction in this note proves invariance, leaving
selection of the legal sector as a separate question. The
[seven-state](../qubit_tag_gap_20261219/SEVEN.md) and
[eight-state](../qubit_tag_gap_20261219/WALL.md) diagonal constructions
now prove uniform gaps at that same range. The existing
[uniformly gapped general constructions](../qubit_range_shrink_20261211/gapper/README.md)
use ranges nine and ten.

## Upper bound by a single physical field

In both models write $X=X_A$, $Y=X_B$ and take the following
three-bit payloads. The five-bit word is the payload followed by 01.

| Letter | 0 | 1 | A | B | X | Y | W (seven states) | P (eight) | Q (eight) |
|---|---|---|---|---|---|---|---|---|---|
| Payload | 000 | 100 | 010 | 001 | 011 | 101 | 111 | 110 | 111 |

Let $D$ be the express-head energy increment, $a$ the ordinary head
energy, and $u_H$ the head-head energy penalty ($U$ for seven states,
zero for eight). Put
$$
 f(b)=D\,\#1(w_b),\quad C=a+u_H-2D,\qquad
 K=h-CI-\tfrac12(f\otimes I+I\otimes f).
$$
Here $f$ as an operator is diagonal. On **every qubit** start a
gate of length eight supported on patterns $x\,01\,y$ with $x,y$
allowed payloads. Its matrix is $K$ on the two payloads and zero off
their span. Also add $D|1\rangle\langle1|+C I/5$ at that qubit.
These definitions give one Hermitian term repeated with single-site
translation symmetry. The field and constant introduce no free
coupling. This is still a block encoding with the original microscopic
coefficient hierarchy.

At aligned starts the gate acts as $K$ on consecutive letters. The
field and constant restore the entire subtracted energy. At offsets
one and four the compulsory 01 conflicts with the true separator.
At offset two the first payload ends in 01 and so does the second.
Hence both lie in $\{B,Y\}$. At offset three both start with 01 and
lie in $\{A,X\}$. These two sets exhaust the possible spurious gates.

Every such head pair is inert. In particular the seven-state emissions
involve $XB$ and $YA$, which are in neither square. For $A,B$ the
word weight is two and for $X,Y$ it is three. Thus the diagonal
element of $K$ on each spurious pair is zero, even on mixed
ordinary-express pairs. Its entire row and column vanish. The sum of
all qubit terms therefore intertwines the parent Hamiltonian exactly
for every ring with at least two words. This argument allows arbitrary
other matrix entries as long as the two stated inert squares obey
the same diagonal identities. No coupling sign or smallness is needed.

There can be more than one valid alignment of the same bit string.
For instance, repetitions of $A$ and $B$ give translates of one
another. One cannot count the translated code spaces as five disjoint
copies of the full spectrum. No assertion about an infrared central
charge follows from invariance alone.

## Lower bound on the range

As in the [six-letter proof](README.md), assume an exact intertwiner on
all encoded inputs for at least one ring with $N\ge8$. Require the
actual off-diagonal support, in either direction, with each specified
entry nonzero. Both families exchange each head with each bit and
have $A1\leftrightarrow B0$. Both may include or omit the data
exchange. The other moves are

* seven states, $WA\leftrightarrow WX$, $WB\leftrightarrow WY$,
  $AW\leftrightarrow WA$, $BW\leftrightarrow WB$,
  $WW\leftrightarrow XB$, $WW\leftrightarrow YA$,
* eight states, $PA\leftrightarrow PX$, $PB\leftrightarrow PY$,
  $0P\leftrightarrow XQ$, $YP\leftrightarrow0Q$,
  $P0\leftrightarrow QA$, $PB\leftrightarrow Q0$.

Assume that constant-string energies $h_{bb,bb}$ in different
classes are distinct. The classes are $\{0,1,W\},\{A,B\},\{X,Y\}$
or $\{0,1,P\},\{A,B\},\{X,Y\},\{Q\}$ respectively.
These inequalities hold for the published small-$t$ schedules with
positive express increment. No differences within a class are needed.

Run [families.py](families.py) with the shared
[enumerator](six.py). The proof of the local conflict test is
unchanged. Every one-letter move depends on its left neighbour,
and no right bond changes just its left letter. In the table each
entry gives the number of assignments reaching the local test after
rotation, span, distinctness and complement pruning. The last column
counts survivors across all lengths.

| States | Data exchange | 3 | 4 | 5 | 6 | Left |
|---:|---|---:|---:|---:|---:|---:|
| 7 | present | 144 | 12200 | 24 | 0 | 0 |
| 7 | absent | 144 | 14760 | 24 | 0 | 0 |
| 8 | present | 0 | 27120 | 624 | 0 | 0 |
| 8 | absent | 0 | 29936 | 1776 | 0 | 0 |

This exhausts the range-seven possibilities. As before, the
argument allows non-Hermitian local operators and independent
couplings. It does not constrain approximate or variable-length
encodings, other isometries, or simulation restricted to selected
sectors.

## Checks and provenance

Run `python3 families.py` using the standard library (about six
seconds locally). It checks both versions of the support against the
candidate counts. Run `python3 eight.py` with NumPy (under a second).
It imports the literal parent builders, checks the support lists and
all three-word windows, constructs the Hermitian $256$ by $256$ term
and compares its full action on every aligned input of a 15-qubit
ring, including leakage, for both families with and without chirality.
The maximum entry error across 1710 columns was below $6\cdot10^{-14}$
at the diagnostic parameters in [the script](eight.py). The size-free
upper bound above is algebraic. Codex GPT-6, 2026-12-19. No independent
review.
