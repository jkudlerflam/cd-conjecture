# Arbitrary spacing with nine reversible pairs on four states

**[Proved, all sectors on fixed finite rings.]** Let
$n\ge1,\ w>0,\ m>2w+|h|$. Use the four-state
[nearest-neighbour bond (9)](RELEASE.md) with the price
below. On $L=(n+7)J_*,\ J_*\ge1$, take $U,r,M$ to
infinity successively and finally $e$ down to zero.
The lowest
$$
                         (n+7)2^{(n+1)J_*}
$$
states approach as a subspace all translates and all
bit choices of the following repeated cells:
$$
                 CC\,0\,d\,x_1\cdots x_n\,0\,1\,0.              \tag{13}
$$
One bit $d$ is unused by the head. The others are
traversed with the two-spin gate (11) and a nonzero
read when $h\ne0$. The first spacing energy is scalar
on the selected spins. The charge of an interacting
microscopic theory and a coupling across walls are open.

## Price

Let $a_j$ be the scalar return at length $j$ [computed
below](#the-return-and-strict-concavity), $a_{-1}=0$.
Define $f_j=w^2a_j$, $\Delta_j=f_j-f_{j-1}$ and
$$
 \lambda=\tfrac12(\Delta_n+\Delta_{n+1}),\qquad
 \sigma=\tfrac12(\Delta_n-\Delta_{n+1}),\qquad
 \nu=f_n-(n+7)\lambda-m .                                      \tag{14}
$$
Both $\lambda,\sigma$ are positive. The sufficient
window in the price can be polynomial in $n$.

## Which dimers emit

Start with [operator (12)](RELEASE.md#full-bounded-operator).
Use $P=\ker D$ within $\mathcal R$, $S=D^+$ and
$B=K+e^2 Z$. Now all C runs are separated by at
least two bits. At order one after sending $M$ to
infinity one obtains
$$
                H_* = P(B-e^2 V S V/2)P.                        \tag{15}
$$
Every $V$ move from $P$ creates a $C0C$. At $e=0$
the operator counts $m$ per singleton and adds the
walks and reads. These conserve all dimers and have
absolute row sum at most $2w+|h|$ per singleton. The
zero space consists of all neutral words, meaning
those with no singletons. This includes all bits.
For fixed length every other level stays positive
for small enough $e$.

Compress (15) to the neutral words. A gap consists
of $k\ge2$ bits between consecutive dimers. Its first
and last bits are 0. At scale $e^2/2$ each dimer
costs one, and each gap gains at most one by the
following complete list of returns.

* If the gap ends in $10$, then $10CC\to C0CC$
  is allowed. For $k\ge4$ it creates one counted
  $C0C$. For $k=3$ it creates two because the other
  wall is one bit away. The gain is respectively
  one or $1/2$. Only reversal on the new $C0CC$
  can restore $P$. In the double case the other
  reversal leaves this occurrence. No other $V$
  pairing reaches $P$.
* If the gap ends in $00$, the $J$ move turns
  $00CC$ into four consecutive C's, or six when
  $k=2$, if allowed at all. The denominator is
  at least two. The only erasure leaving a neutral
  word in $P$ is on the original triple. Indeed
  a run of four must retain two consecutive C's,
  and the last C of the run cannot be erased.
  A run of six must leave two dimers. These tests
  give at most $1/2$ and include a single wall
  around the ring.

It follows that the zero space of this compression
is precisely the neutral words $P_*$ with all gaps
ending in $10$ and $k\ge4$, including the empty
wall set. These words are exact zero vectors of
(15) even before neutral compression. There is no
$00C$ trigger and the $V$ return to $P$ is unique.
On the remaining neutral space the coefficient is
strictly positive. Coupling to singletons changes
it by $O_L(e^4)$ in energy. This proves that $P_*$
is the whole kernel for sufficiently small $e>0$ at
fixed $L$. The argument uses no uniform cutoff
on $e$.

## First spacing coefficient

Set $\xi=1/M$. At spectral parameter $O_L(\xi^2)$
the complement inverse in (12) is
$$
 2\xi^2[S-\xi e S V S
       +\xi^2(e^2 S V S V S-2S B S)]+O_{L,e}(\xi^5)
$$
with the indicated zero extension. Write $H_1,H_2$
for the next two Schur coefficients on $P$. One has
$$
 H_1=P[-e(BSV+VSB)+e^3 V S V S V/2]P .
$$
Parity of total C number is preserved by (15) and
reversed by $H_1$, giving zero compression on $P_*$.
Moreover the odd sector has a fixed positive gap
as $e\downarrow0$ since every odd word has a
singleton. There is no inverse factor $e^{-2}$
from the other neutral layouts in the second return.
For the order-$\xi^2$ coefficient use $S B P_*=0$,
which holds because $K$ kills these words and
$Z$ is diagonal on them. Multiplication gives
$$
 \begin{aligned}
 H_1P_*&=-e P K S V P_*+O_L(e^3),\\
 P_* H_2 P_*&=e^2 P_*(\nu N_{CC}+V S K S V)P_*+O_L(e^4).
 \end{aligned}
$$
For example the two mixed terms with two $V$'s
and one external $B$ vanish by $S B P_*=0$.
The leading energy after (15), divided by
$\xi^2 e^2$ and sent to the stated limits, is
therefore given on $P_*$ by
$$
 P_*[\nu N_{CC}+V S K S V
            - V S K P(P K P)^+P K S V]P_* .                    \tag{16}
$$
Here the inverse acts only on odd words. These
expansions at fixed volume are justified by Schur
inertia at real thresholds of order $\xi^2$,
first keeping $e>0$ fixed. The positive gap of
(15) above $P_*$ at that $e$ gives the second
Schur step. The intermediate components go to zero
by the eliminated equations.

On $P_*$ the vector $S V$ only adds one singleton
on the $1$ of an ending $10$, giving $C0CC$.
Its read is blocked by $C1C$. The only move away
is to the left. A preceding 1 would send $1C0$
to $C01$ with a forbidden $1CC$ to the right.
A preceding 0 sends $0C0$ to $C10$, with
amplitude $-w$. This has no $D$ charge precisely
when $k\ge5$. At $k=4$ the extra head would be
one bit away from the preceding wall. No left
step, even a charged one, can give another $S V$
image from $P_*$ since the singleton is no longer
in $C0CC$. Thus the second term of (16) is
$m N_{CC}$.

The surviving source is exactly
$$
 CC\,0\,d\,x_1\cdots x_j\,010\,CC
       \ \longrightarrow\
 CC\,0\,d\,x_1\cdots x_j\,C1\,0\,CC,\qquad j=k-5\ge0 .
$$
It puts the head on the rightmost cut. The usual
walk visits all $j+1$ cuts of the intervening
$j$ spins. Crossing $d$ or the final 0 is blocked
by $D$. Different gaps cannot communicate, and
at this cut with memory 1 the original neutral
word can be reconstructed uniquely. These statements
also apply when the two indicated walls coincide.
Hence (16) is diagonal, with energy $\nu+m$ per
wall less $f_j$ on an emitting gap and no gain on
any other gap.

## The return and strict concavity

Use the spin coordinates at the starting cut and
transport by the inverse gates as the head moves
to the left. The hop becomes $-w I$. The read in
units of $h$ at distance zero and at distances
$r=1,\ldots,j$ becomes, respectively,
$$
          Y_c,\qquad -Y_i X_{i+1}\cdots X_j X_c,\quad
                                      i=j+1-r .
$$
Here $c$ is the memory at the right end. Indeed
$G$ conjugates first-spin $Y,X$ into $-Y\otimes X$
and $X\otimes X$. These $j+1$ Hermitian involutions
anticommute pairwise. They all have zero diagonal
on memory 1. Inverting from the opposite end
preserves a scalar plus a real vector in these
generators. The scalar $a_j$ is the normalized
trace of the starting inverse block and its exact
compression on memory 1. To compute it, start at
$a_{-1}=b_{-1}=0$ and iterate
$$
       x=m-w^2 a_{j-1},\qquad y^2=h^2+w^4 b_{j-1}^2,\qquad
       a_j=\frac{x}{x^2-y^2},\qquad
       b_j^2=\frac{y^2}{(x^2-y^2)^2}.                            \tag{17}
$$
Here $b_j$ measures the length of the vector.
Positivity follows already from $m>2w+|h|$.

For a common Clifford list label each subsequent
read by its distance. The starting inverse block
$R_j$ on the first $j+1$ cuts is obtained from
the block on the last $j$ by the map
$$
             X\longmapsto (m+h\Gamma_0-w^2 X)^{-1}.
$$
For comparisons one can take the longer tape's
representation throughout. Formula (17) makes
the normalized traces independent of the chosen
list. Use $R_{-1}=0$ and put
$m-|h|=2w\cosh s,\ m+|h|=2w\cosh t$.
By induction, the block and every interpolated
inverse used in adding the last cut at length
$j$ lie between $q_{j-1} I$ and $e^{-s} I/w$
for $j\ge1$, where
$$
             q_i=\frac{\sinh((i+1)t)}{w\sinh((i+2)t)}.
$$
Indeed the lower comparison at length $i$ with
all cuts present follows from
$q_i=(m+|h|-w^2 q_{i-1})^{-1}$, starting at zero
for $i=-1$. The upper constant is the fixed point
for $m-|h|$. Extension is strictly increasing by
order of the inverse map. Its derivative on a
positive increment $B$ is $w^2 R B R$ for the
current inverse $R$. Integrating along the linear
interpolation between the two suffix blocks and
taking normalized traces gives
$$
        0<(w q_{j-1})^2\Delta_{j-1}
                 \le\Delta_j\le e^{-2s}\Delta_{j-1}
                 \quad (j\ge1).                                \tag{18}
$$
This proves strict concavity for every allowed $h$.

For the price (14) each gap together with its
dimer has length $j+7$ where $j=k-5\ge-1$.
Add $\lambda$ times length to its energy. By (18)
this gives zero precisely for an emitting gap with
$j=n$, at least $\sigma|j-n|$ at every wrong
length, and $f_n$ on a nonemitting gap of target
length. The all-bit sector costs $\lambda L$
after the same shift. This proves (13) and the
multiplicity, since the CC's distinguish the
$n+7$ translates. Replacing $\nu$ by $\nu+\eta$
retains the same strict comparison for
$|\eta|<(n+7)\sigma$ by shifting instead by
$\lambda-\eta/(n+7)$ per site.

For instance set $s=1/(n+2),\ t=2s$ and take the
positive read from the above definitions. Iteration
of (18) gives
$$
 \sigma\ge\frac{1-e^{-2s}}2\,
       \frac{w^2}{m+|h|}
       \frac{\sinh^2 t}{\sinh^2((n+1)t)} .
$$
This is at least a positive numerical constant
times $w/(n+2)^3$. It bounds the spacing margin
in the final coefficient. The microscopic
hierarchy in (9) is still required.

## Checks

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 selection.py` here with NumPy in
about a second. The [script](selection.py) checks
every gap arrangement and bit string with a dimer
at the origin from length 8 through 14, including
all 2832 rooted neutral words. It tests the neutral
gain, the source, the charged returns and then
inverts the physical path up to six data spins.
[Output](selection.txt).
