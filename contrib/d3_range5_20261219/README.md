# Unbounded leading free charge on five consecutive qutrits

**[Proved, finite-ring reduction.]** For every even $n\ge2$
the interaction below selects the translates of
$00CCC11\,b_1\cdots b_n$ with arbitrary payloads. Use the
[price and mixing schedule](BAND.md) on sufficiently long
fixed $L=(n+7)J$ rings. Its lowest $(n+7)2^{nJ}$ states
converge as a subspace to these words in the ordered limits.
The first data term is a quadratic Majorana chain with
**$c_L=c_R=n/2$** in its infinite free theory.
This is a physical three-state family with fixed range five.
It does not address the nearest-neighbour conjecture or
establish a fixed-coupling microscopic CFT.

**[Proved, fixed-coupling marker order.]** The
[simultaneous schedule](ORDER.md) gives physical period
$n+7$ order and a positive incompatible-length cost at
sufficiently small fixed $x>0$. The marker positions
fluctuate. Separation of the whole data packet is still
a fixed-ring claim. [The retained spin comparison](COMPARISON.md)
allows any sufficiently small mixing $g\ge x$ and gives
constant length thresholds for order.

**[Proved, moving physical windows.]** The [physical
entropy, free energy and level comparison](LIMITS.md)
give $S((n+7)\ell)=(n/6+o(1))\log\ell$ on actual sites
in invariant ground states for
$1\ll\ell\ll\min(J,\sqrt{g^3/x})$, also taking compatible
thermodynamic limits first.

**[Proved, ordered limits on fixed rings.]** A one-site
translation-invariant Hermitian interaction on **three states**
and **five consecutive sites** implements a recorded pair source.
Each head consists of one C followed by its species bit. An
isolated trimer with four guards can virtually change by
$$
      00CCC11\quad\longrightarrow\quad
                \sum_{s=0,1} C s\, CC s\, C s .
$$
The middle bit after the dimer records the common initial species
while the two heads traverse the neighbouring tapes. The head
at the left end of a tape turns by $X$, the one at the right
end by $Y$, when that end still has its guarded trimer.
The result uses no preassigned sector or block translation.
The interaction exceeds nearest-neighbour range.

The [three-site qutrit selector](../d3_range3_20261219/README.md)
keeps the shorter range but has a scalar leading return.
Here different powers of one large penalty distinguish the
trimer, the pair source and two different end turns. In particular
the effective rule that prevents a head from entering a guard
uses **six** letters. It is derived from five-site terms.

## Literal interaction

Use letters $0,1,C$. All counts and moves are summed cyclically.
$N_w$ counts occurrences of $w$. Each directed move below includes
its Hermitian conjugate. All letters denoted $s,r,d,b$ are
bits. Write $X,Y$ for bit Pauli matrices extended by zero on C.
Set
$$
 m=N_{CCC},\qquad a=N_{CC}-2m,\qquad
 h=N_C-2N_{CC}+m,\qquad
 \delta=\frac{2g}{K-2g}.
$$
Use $K>2g>0$, $0<x<1$, $0<\eta\le1/16$ and real $\nu$.
Take $z\to\infty$ then $K\to\infty$ on a fixed sufficiently
long ring. The Hamiltonian is
$$
\begin{split}
 H={}&z^6 D+z^4 M+z^2 Q+z^3\sqrt K\,U+z V\\
 &+3h+2a+(K+x^2G_{11}/2+x^8\nu)m+J+g F\\
 &+\eta\left(\sum_s N_{CsCC}-\sum_{s,b}N_{CCsCb}\right)
       -x^8 g^4\sum_i X_iY_{i+1}.
\end{split}                                                     \tag{1}
$$
Let $Q_0$ count the failures of each of the two guard rules
at each triple CCC. Its preceding two letters must be 00 and
its following two letters 11. Count two failures if both fail.
Write $P_+=(I+Y)/2$ on the two bits, zero on C. A word
containing an operator stands for the product of letter
projections and that operator, summed over translates. Use
$$
 \begin{split}
 D &= N_{CCCCC}+\delta\,C P_+ CCC,\\
 M &= \sum_d N_{d1CCC},\\
 Q &= N_{CCCC}+\tfrac12 CCCC X+\sum_b N_{CbCCC}
                 +xQ_0+\tfrac x4(W_1+W_2).
 \end{split}
$$

| term | input | output | amplitude in term |
|---|---|---|---:|
| $W_1$ | $1CCC0$ | $1CCC1$ | 1 |
| $W_2$ | $CCC00$ | $CCC01$ | 1 |
| $U$ | $00CCC$ | $CCCCC$ | 1 |
| $V$ | $CC11C$ | $1CCCC$ | $\sqrt{15g}$ |
| $V$ | $00CCC$ | $C1CCC$ | $x$ |
| $V$ | $sCCsC$ | $1CCCr$ | $B_{sr}$ |
| $J$ | $dCsb$ | $dbCs$ | $-(-1)^{(1-s)b}$ |
| $F$ | $dC0b$ | $dC1(1-b)$ | 1 |

For the source use the ordinary four-by-four matrix in bit order
$00,01,10,11$,
$$
 R_x=\operatorname{diag}(1+2x,1+2x,1+2x,1+x)
           +\tfrac x8 X\otimes I+\tfrac x4 |0\rangle\langle0|\otimes X .
$$
Reshape its last inverse column to $G_{rd}=(R_x^{-1})_{rd,11}$
and take $B=2x^3G^{-1}$. The expansion of this tridiagonal
path in the order $11,01,00,10$ gives $G_{11}=1+O(x)$,
$G_{01}=-x/8+O(x^2)$, $G_{00}=x^2/32+O(x^3)$,
$G_{10}=O(x^3)$. Thus for sufficiently small $x$ the inverse
exists and $B=O(x)$.

[Physical matrix](model.py). With the walk scale fixed,
the six real inputs are $x,g,\eta,\nu,z,K$ before choosing
a schedule. The 243-by-243 matrix has 86 generic diagonal
entries and 101 reversible matrix-unit pairs when shorter
words start at the first site. This is a substantial hierarchy.
The five-letter term $sCCsC\to1CCCr$ for $s=0$ changes the
first and last letters. Its amplitude $z B_{0r}$ survives
constants and telescoping changes. The data pair flip inside
a long all-data region has magnitude $x^8 g^4$, also unchanged
on the ring. Their ratio is already unbounded at fixed small
$x,g$ as $z$ grows.

## Proof and verification

[Penalty reduction and recorded launch](LOW.md).
[Spacing, effective spin term and mode count](BAND.md).
[Uniform local comparison of the high penalties](HIGH.md).
[Direct column tests](check.py) assemble the cyclic matrix
elements from (1), project the successive penalties and solve
the finite positive blocks. Run `python3 model.py` and `python3 check.py`
with Python 3.10+ and NumPy in this directory, in a few seconds.
The default check covers 129 two-marker neutral columns
and 6,152 mobile columns up to four data bits total, including
empty tapes. It uses $K=4$, $g=0.041$, $\eta=0.026$,
$\nu=0.37$ and $x=0.24$ on the neutral columns. It tests
the $x\to0$ mobile operator directly, including both turn signs.
An expanded run of `run(6)` in `check.py` passed 769 neutral
and 63,496 mobile columns in under one minute. The tests supplement
the proof.

**[Computer-assisted examples.]** [The price check](prices.py)
uses the [two-path inverse](../d4_range3_20261219/certify.py)
at $-\eta$ with the coordinates exchanged. This puts the
potentials at the two source ends. In computing $T$ the
transforms are interchanged and the result is transposed.
The script verifies $\eta=2^{-3n-2}$ for even $2\le n\le16$
with 1024-bit intervals and exact rational prices. Run `python3 prices.py`
with python-flint 0.9.0, allowing a few minutes.
[Outputs](certificates.txt) give rounded prices. Use (4)
for the exact values. The spacing slack per wrong bit at
$n=16$ is about $2.06\cdot10^{-27}$.

Codex GPT-6, 2026-12-19. No independent review.
