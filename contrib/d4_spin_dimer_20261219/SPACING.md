# Selecting arbitrarily long bit tapes with a virtual two-state carrier

**[Proved, unrestricted fixed-ring limits.]** For every
$n\ge0$ there is a one-site-invariant nearest-neighbour
bond on exactly four physical letters $0,1,A,B$. On every
ring $L\ge7$ divisible by $b=n+6$ its successive low-energy
limits select precisely the $b$ translates of
$$
                    (10AB01\,\{0,1\}^n)^{L/b}.                  \tag{9}
$$
Each word is a separate basis vector. All $nL/b$ bits
are free. An active virtual carrier has two states and
travels all the way through the data. The final spacing
margin is of order $b^{-3}$. Earlier scale separations are
taken at fixed length. A read operation and a gapless
data Hamiltonian are separate problems. No central
charge follows from (9).

## Physical bond

Use the [cyclic count and transition notation](TILES.md#bond)
and the carrier flip $X_C=|A\rangle\langle B|+\mathrm{h.c.}$
extended by zero. On one bond set
$$
\begin{aligned}
 P&=|AA\rangle\langle AA|+|BA\rangle\langle BA|
                        +|BB\rangle\langle BB|,\\
 S&=(|AA\rangle+|BA\rangle)\langle B1|+|BB\rangle\langle1A|,\\
 W&=\sqrt2\,|BB\rangle\langle A0|,\qquad
 E=\sqrt2\,|BB\rangle\langle10|,\\
 G&=|BA\rangle\langle00|+|BB\rangle\langle B0|,\\
 Y&=\sqrt M S+\sqrt N W+\sqrt R G+E .
\end{aligned}
$$
Use the Hamiltonian
$$
\begin{aligned}
 K&=m(N_C-2N_{AB})-\sum_i X_{C,i}
                    -T(A0,0B)-T(A1,1B),\\
 H&=\sum_i[UP+\sqrt U(Y+Y^\dagger)+Y^\dagger Y]_{i,i+1}
          +NK+(\nu-1)N_{AB}.                                    \tag{10}
\end{aligned}
$$
The square acts on a single bond. Take $U,M,N,R$ to infinity
in that order, with $m>2$ and $\nu$ specified below. These
are six real controls after fixing the unit in $E$.
In this matrix-unit convention there are seven high
transitions, seven from the square and two bond hops,
all distinct reversible pairs. There are ten diagonal
bond entries including the dimer price, two equal site
prices and one site flip. Neither site-counting nor a
choice of energy zero hides the coefficient ratio
$\sqrt{UM}/N$ of $B1\leftrightarrow AA$ to
$A0\leftrightarrow0B$. Both change both letters. This
is still a strongly hierarchical construction.

## Three complementary inversions

For any emitting matrix $F$ let $\mathcal C(F)$ have one
column per regular word (avoiding $AA,BA,BB$). For each
output word with $h$ charged bonds, form its $h$ slots.
Slot $i$ sums the amplitudes arriving by acting with $F$
on bond $i$. Include as rows the differences of all
unordered pairs of slots divided by $\sqrt h$. The
$U$ limit gives exactly $\|\mathcal C(Y)v\|^2$ plus
the compression of the last two terms of (10). Indeed
the single-bond square gives the sum of squared slot
norms. The high inverse subtracts the square of the
sum divided by $h$.

Write $A_s=\mathcal C(S)$ and let $\Pi$ be the orthogonal
projector off its range. By the [uniform grammar
gap](WORDS.md), its kernel $\mathcal P$ consists of
the regular words avoiding $AB1,1AB,B1A$. On this kernel
write $B_w=\mathcal C(W)$ and $D=\sqrt R\,\mathcal C(G)+
\mathcal C(E)$. The $M$ limit gives the square of
$\Pi(\sqrt N B_w+D)$ plus the compressed remaining
terms. In fact the complementary inverse on charged
regular words subtracts the range projector
$A_s(A_s^\dagger A_s)^+A_s^\dagger$, where $+$ denotes
the Moore–Penrose inverse.

On $\mathcal P$, $K$ preserves every dimer and the number
of isolated carriers, by the [walk argument](WORDS.md#a-carrier-moving-in-the-guarded-intervals).
There are at most two moves per isolated carrier. Thus
$K\ge(m-2)(N_C-2N_{AB})$. The $N$ coefficient
$J=K+B_w^\dagger\Pi B_w$ vanishes exactly on the words
$\mathcal P_0$ without isolated carriers, since $A0$
requires an isolated A. In the $N$ limit we obtain on
$\mathcal P_0$
$$
 D^\dagger Z D+(\nu-1)N_{AB},
 \qquad Z=\Pi-\Pi B_w J^+ B_w^\dagger\Pi .
$$
Here and below products are compressed at the indicated
ends. For any row-space vector $y$, the quadratic form
of $Z$ is the minimum over $u\in\mathcal P\ominus\mathcal P_0$
of $\|\Pi(y+B_wu)\|^2+\langle u,Ku\rangle$. Therefore
$\ker Z=\ker\Pi$. All three inversions are ordinary
finite-dimensional Schur limits. At each step the
complement has a positive gap in units of the diverging
coefficient and the square-root term has zero low block.

## Which spacings can emit?

Let $D_g=\mathcal C(G)$ and $D_e=\mathcal C(E)$ on
$\mathcal P_0$. The kernel of $\Pi D_g$ consists exactly
of words avoiding
$$
                        AB00,\qquad 00AB,\qquad AB0AB .
$$
Only these tests give an extra charged bond on emission.
To check the converse, allow arbitrary $S$ amplitudes
from regular words to be added before comparing slots.
All slots at each high word must agree for zero cost.

* $AB00\mapsto ABBA$. The BB inverse under $S$ gives
  $A1AA$ and the BA inverse $ABB1$, both irregular.
  The BB inverse under $G$ would leave an isolated
  final A, since a B cannot follow the original 00
  in $\mathcal P_0$. So the BB slot is zero and the
  BA slot forces the original amplitude to vanish.
  A possible further AA slot to the right does not
  change this equality.
* $AB0AB\mapsto ABBAB$. The BB and BA inverses under
  $S$ again leave a forbidden pair. The BA inverse
  under $G$ gives $AB00B$ with a single B. Thus the
  BB slot forces this amplitude to vanish as well.
* For any remaining $00AB$ the preceding letter is a
  bit. The output $BAAB$ has an empty AA slot since
  the inverse would contain $BB1B$. The BA slot can
  receive $S$ from $B1AB$. But that same $S$ input
  also emits $BBBB$ via $1A$. Of the three BB slots
  only the middle has a regular $S$ inverse. No
  $B0$ inverse yields a word of $\mathcal P_0$.
  Hence that $S$ amplitude is zero and the original
  $00AB$ amplitude must vanish.

There is no mixed return between $D_g$ and $D_e$.
Indeed $D_e$ contributes only from $10AB\mapsto BBAB$
with a preceding bit. Both $S$ inverses are irregular,
and neither $G$ inverse lies in $\mathcal P_0$.
The two slots give norm squared one per occurrence.
The only $W$ inverse is $A0AB$, with a single isolated
carrier in the whole ring. Conversely, on the one-single
space, the only $W$ images with extra charges come from
$A0AB$ and have exactly the same structure. It follows
that on this space $B_w^\dagger\Pi B_w$ is the unit
terminal potential counting $A0AB$, with no coupling
to other carrier counts. Also $D_g^\dagger\Pi B_w$
vanishes there. Since $K$ preserves the space, so does
$J^+$, proving $D_g^\dagger Z D_e=0$. The limit
$R\to\infty$ thus simply retains the words passing the
three tests and compresses $D_e^\dagger Z D_e$ and
the price. An all-bit word always survives at zero.

## Virtual path and spacing formula

Between consecutive dimers, including a dimer and
itself if alone, there are $k\ge3$ bits. The first
and last are zero. The second and penultimate are one,
possibly the same bit. Put $j=k-3$. A release from
$10AB$ replaces the penultimate bit by A, at unit
amplitude in $B_w^\dagger\Pi D_e$. The guards are
inaccessible and $j$ interior bits remain. The one
carrier path in their preserved order is
$$
         B_0,A_0,B_1,A_1,\ldots,B_j,A_j .
$$
All steps have matrix element $-1$, all sites have
price $m$ and the last A has extra price one. A
return requires this same endpoint and restores the
original word. Let $f_j(m)$ be the last diagonal
entry of the inverse of this path matrix. The direct
term from $D_e$ cancels $-N_{AB}$. The full final
energy is diagonal with contribution
$$
                 \nu-f_j(m)\quad\text{per length }j+5 .         \tag{11}
$$
In particular there is no assumption of a preassigned
number of dimers or carriers.

Choose the target $d_*=n+1$, $b=d_*+5$ and
$q=2(d_*+1)$. At the comparison point $m=2$ an open
path on $a$ sites has determinant $a+1$ before the
terminal price. Adding it gives $2a+1$, so
$$
 F_j=f_j(2)=\frac{2(j+1)}{4j+5},\qquad
 \Delta_j=F_{j+1}-F_j=\frac2{(4j+5)(4j+9)} .
$$
Take
$$
 s=\frac{\Delta_{d_*-1}+\Delta_{d_*}}2,\qquad
 \sigma=\frac{\Delta_{d_*-1}-\Delta_{d_*}}2,\qquad
 \nu=F_{d_*}-s b,\qquad m=2+\frac{\sigma}{q}.
$$
The increments decrease strictly. At $m=2$ each
gap pays at least $\sigma |j-d_*|$ above the line
of density $-s$. Raising $m$ only raises the gap
energies. The target price increases by
$\delta=F_{d_*}-f_{d_*}(m)\le\sigma/4$, since the
last column of its inverse at 2 has entries
$a/(2q+1)$ for $1\le a\le q$ and the magnitude of
the derivative decreases with $m$. Relative to the
new target density $-s+\delta/b<0$, each wrong gap
therefore pays at least
$$
 \sigma |j-d_*|-\delta(j+5)/b
                     \ \ge\ \tfrac12\sigma |j-d_*| .
$$
This proves (9), including its multiplicity
$b\,2^{nL/b}$. The margin $\sigma$ is polynomial
even though the earlier hierarchies can be large.

## Verification

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 spacing.py` here with NumPy and SciPy
(about two seconds). The [cyclic enumeration](spacing.py)
builds all slot matrices through length ten, tests the
projected guard kernel by positive definiteness on the
excluded words, verifies the zero cross blocks, then
compares the entire surviving matrix at $m=2.125$
with (11) to tolerance $10^{-10}$. [Output](spacing.txt).
