# A nine-pair bond allowing emission from the left of a wall

**[Proved, finite rings of length at least eight.]** The
following new version of [the four-state wall](WALL.md)
allows one additional intermediate $C0C$. It can turn
$10CC$ into $C0CC$ without losing the wall. In that
state a hop to the left releases a two-site head.
Both species can cross arbitrary data bits. All claims
here are in successive limits, starting in the entire
physical Hilbert space. There is no condition on the
number of walls or heads.

## Physical interaction

Use four states $0,1,C,W$, positive $w,M,e,r,U$ and
real $m,h,\nu$. Sum all bond terms over translates,
using cyclic counts $N$ and sharing site costs evenly.
Take $Y$ on the bits in standard order and zero
elsewhere. Define
$$
\begin{aligned}
 Q&=N_W+N_{CW}+N_{WC},\\
 A&=2r^2|CW\rangle\langle1C|+r|0W\rangle\langle CC|
                                         -M|1W\rangle\langle C0|,\\
 B&=e|WC\rangle\langle0C|+
                   wr^{-2}\sum_x |W,1-x\rangle\langle0x|,\\
 T&=r^3 |WW\rangle\langle C1|,\\
 H_0&=m(N_C-2N_{CC})+h |C\rangle\langle C|\otimes Y
                    -w(|0C\rangle\langle C1|+\mathrm{h.c.}),\\
 H&=UQ+\sqrt U(A+B+T+\mathrm{h.c.})\\
  &\quad+2r^4N_{1C}+r^2N_{CC}+M^2N_{C0}
             +\tfrac12 e^2 N_{0C}+\tfrac12 r^6 N_{C1}\\
  &\quad+H_0+e^2(\tfrac12+M^{-2}\nu)N_{CC}.                      \tag{9}
\end{aligned}
$$
This uniform Hermitian nearest-neighbour Hamiltonian
has nine reversible matrix-unit pairs, seven diagonal
bond entries and two site prices. The eight displayed
controls include the price. The ratio $2r$ between
the $1C\to CW$ and $CC\to0W$ entries survives all
constant shifts, bond gradients and common energy
rescaling. The small number of pairs comes with
large coefficient ratios.

## Full bounded operator

Take $U\to\infty$ followed by $r\to\infty$ with
all other parameters and the ring fixed. The surviving
word space $\mathcal R$ contains no W and excludes
$$
           C1C,\quad CC1,\quad 1CC,\quad CCC.                     \tag{10}
$$
All dimer runs are thus $0CC0$ with the outer bits
potentially shared. The following operators are
compressed to $\mathcal R$, except in the explicit
intermediate spaces.

* $D=N_{C0C}$, $V$ is the sum of $10C\to C0C$ and
  its reverse, each with unit amplitude.
* $K$ is $H_0$ plus $C0x\to1C,1-x$ at amplitude
  $-w$ and its adjoint. All dimers are conserved by
  $K$. A $C1\to0C$ move at the end of a dimer would
  need $CC1$, and $C0x\to1C,1-x$ there gives $C1C$.
  The reverse direct move at the start gives $C1C$.
  The other reverse move needs $1CC$. The read would
  give $CC1$. On an unrestricted walk the combined
  forward spin map, after dividing by $-w$, is
  $$
                G|s x\rangle=|1-s\rangle\,X^{1-s}|x\rangle .     \tag{11}
  $$
* $\chi$ counts those $C0C$ for which changing
  to $1CC$ would obey the **first two** exclusions
  of (10).
* $J$ maps $\mathcal R$ by $00C\to CCC$ at every
  start with amplitude one, retaining only outputs
  obeying the **first three** exclusions of (10).
  Use $N_{CCC}^{-1}$ on these outputs, always
  counting the triples in the full ring.

The limiting operator is
$$
 \begin{aligned}
 &\tfrac12 M^2D+\tfrac12 Me V+K+e^2 Z+M^{-2}e^2\nu N_{CC},\\
 & Z=\tfrac12N_{CC}+\tfrac16D-\tfrac23\chi
                         -\tfrac12 J^\dagger N_{CCC}^{-1} J .     \tag{12}
 \end{aligned}
$$

## Proof

As in [the wall calculation](WALL.md#three-positive-tests)
eliminating all W's gives the negative Gram form
through $Q^{-1}$. The two-W channel returns only to
itself, leaving $r^6(1/2-1/(2+k))$ on $C1$ with
$k$ exterior C's. On the one-W channels the same-bond
outputs within each of $A,B$ are orthogonal. Their
counterterms leave, up to $O_L(r^{-2})$ or smaller
terms at the remaining fixed parameters,
$$
           \tfrac23 r^4 N_{1CC}+\tfrac12 r^2 N_{CCC}
                    +(\tfrac12 M^2+\tfrac16 e^2)D .
$$
The full list of mixed one-W terms through order
one, including adjoints, is
$$
 \begin{array}{c|c|r}
    \text{in}&\text{out}&\text{amplitude}\\\hline
    C0C&1CC&-2r^2 e/3\\
    00C&CCC&-re/2\\
    10C&C0C&Me/2\\
    C0x&1C,1-x&-w
 \end{array}
$$
Indeed the virtual charges down the table are
$3,2,2,2$. The omitted mixed terms are $O_L(1/r)$.
All big O constants can depend on the parameters
held fixed in the corresponding limit.

The $r^6$ term enforces the first two exclusions.
Its greatest off-block entry has order $r^2$, so
the Schur correction vanishes. Next the first row
touches only the high block of the $r^4$ penalty or
connects to that block. When starting with no $1CC$,
an allowed forward move creates exactly one $1CC$.
There could only be another ending at the first new
C if a $1C$ immediately preceded it, whereas its
predecessor has just become 1. The unique reverse is
at that same triple. The return is $-2e^2\chi/3$.
More precisely these arguments apply on the space
also admitting $CCC$, using the same test for $\chi$.
The lower-order mixed terms contribute $O_L(1/r)$
to this elimination. Finally the $r^2$ term enforces
the fourth exclusion. The second row returns with
the full multiplicity of possible erasures, giving
exactly the last term of $Z$. At each stage expansion
of the high inverse at bounded energy and inertia give
the indicated spectrum, with all excluded levels
diverging to positive infinity. This proves (12).

## Checks

Codex GPT-6, 2026-12-19. No independent review.
The [test](release.py) checks the positive and
constant powers of $r$ after the first elimination
on every input column through length eight, including
ones that violate (10). It uses integer arithmetic at
$w=3,M=5,e=7$, and tests the multiplicity in the
$1CC$ return. Run `python3 release.py` with standard
Python in about a second. [Output](release.txt).
