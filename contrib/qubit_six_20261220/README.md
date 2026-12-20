# Unbounded leading free charge on six consecutive qubits

**[Proved, computer-assisted, ordered limits.]** For every even
$n\ge2$ a one-site translation-invariant Hermitian qubit chain with
terms on **six consecutive sites** has leading free Virasoro charges
$c_L=c_R=n/2$. Use rings of $5(n+6)J$ physical qubits with $J$
sufficiently large. No sector is imposed. The limiting spin
description has $5(n+6)$ choices of origin. The construction uses
large coefficient ratios and frozen origins. Its interacting CFT
at fixed couplings and the nearest-neighbour problem remain open.
A [local comparison](LOCAL.md) controls the pressure and low levels
uniformly in ring size. The [physical entropy](MATCHING.md) on
$5(n+6)\ell$ consecutive qubits is $(n/6+o(1))\log\ell$ in
a growing window. [Full-period order and momentum replication](ORDER.md)
persist at sufficiently separated fixed couplings.

The point is to simulate a **neighbourhood** of the leading penalty
of the [alternating five-state chain](../d5_recorded_20261219/ALTERNATING.md).
The whole schedule eventually lies there after normalization.
The [seven-site construction](../qubit_seven_20261219/README.md)
works on arbitrary five-state bonds.

## The simulated neighbourhood

Use basis order $0,1,A,B,W$. Set
$$
 h_0=|AB\rangle\langle AB|+
        (|BW\rangle+|WA\rangle)(\langle BW|+\langle WA|).
$$
Let $O$ be the product in listed order of the real reflections
$I-2vv^\mathsf T/(v^\mathsf T v)$ for
$$
     (0,0,1,2,-2),\quad(-2,2,2,-1,-1),\quad(2,0,-1,2,-1).
$$
Write $\widehat h=(O\otimes O)h(O\otimes O)^\mathsf T$.
On Hermitian $25$ by $25$ matrices use the maximum absolute
real coordinate in the upper triangle, separating real and
imaginary parts. Every bond with
$$
               \|\widehat h-\widehat h_0\|_{\max}
                        \le 5\cdot10^{-13}                          \tag{1}
$$
has the simulation below. On $5N$ qubits for fixed sufficiently
large $N$, in order $T\to\infty$ then $R\to\infty$, the bounded
spectrum converges with multiplicities to five copies of the
$N$-site periodic sum of $h$. Other levels diverge positively.
The band converges as a subspace to five translated code spaces,
with $O$ on each parent site before encoding.

To obtain the claimed family use bond (8) of the alternating
construction divided by its largest scale $U$. At fixed lower
parameters the normalized bond tends to $h_0$ as $U\to\infty$.
Thus (1) holds eventually, including for the explicit power
schedule there as $M\to\infty$. Multiply the six-qubit interaction
by $U$ to restore parent units. First take both simulation limits
at fixed parent, then the full parent limits, with the same
price, subtractions and rescaling as in that theorem. This
transfers its unrestricted selection and free spin band.
The additional five origins replicate the spectrum without
multiplying the charges.

## Physical terms

Use the [modified five words](../qubit_seven_20261219/SHARED.md)
in order
$$
                00001,\quad00101,\quad10001,\quad10101,\quad11101.
$$
The first three bits are data $x$, the last two the separator 01.
Write $\Sigma$ for summation over every qubit start, $N_s$ for
cyclic pattern counts. A good six-bit string occurs in some
word concatenation. Define $Q$ by counting all other strings
with weight one, except as follows.

| Weight | Strings |
|---:|---|
| 0 | 011011 |
| 2 | 100100, 110011, 111001 |
| 3 | 000101 |

Put $P=N_{011011}$, $v=11010$, $w=11100$ and
$$
 V=\Sigma\big(|1w\rangle\langle1v|-|w1\rangle\langle v1|\big).
$$
For each of the 217 rows $(j,x,z,\text{numerator})$ of
[point.txt](point.txt) include $a_m|z\rangle\langle x|$ in a
six-site matrix $G$. The index $j=0,1,2$ records the position
of the six bits in a segment of the form $x_1\,01\,x_2$ of
length eight. It is **not** a restriction on the sum over
translations. The last column initializes the solve below.

For the direct Hermitian matrix $F$ use the 113 upper positions
from the function `direct` of [six.py](six.py). In each of the first
three phases take pairs of good six-bit strings in lexicographic
order. Keep a position if the indicator vector of its logical
upper positions, defined below, is independent over the field
of two elements of those already kept. Include the conjugate
entry for each strict upper position.
The Hamiltonian is
$$
 H_2=T^2 Q+T\big[P+\sqrt7 R(V+V^\dagger)
                  +\Sigma(G+G^\dagger)\big]+R^2 N_v+\Sigma F.        \tag{2}
$$
This has at most 315 reversible pairs and 44 diagonal positions
in padded six-qubit matrix units, using $217+2+96$ and
$25+2+17$ respectively. The solve uses 643 real variables
including the 17 direct diagonals. They are fixed by the
prescription for a given target and introduce no additional
independent family controls besides the two simulation ratios.
For a measure of hierarchy the diagonal energy per site on
zeros exceeds that on the repeated first word by $T^2+O_R(1)$,
whereas the splitting between any two uniform codeword
repetitions is bounded at fixed $R$. Identity shifts, telescoping
changes and a common scale do not remove the hierarchy.

## Fixed-ring proof

All finite pattern facts below are checked by [local.py](local.py).

1. Let $E$ mean that every six-bit test is good, equivalently
   $Q=P=0$. At the $Q=0$ step both directed emissions go into
   $Q>0$ and their adjoints kill $Q=0$. Indeed every $z$ has
   positive weight and no zero-weight six bits contain $w$.
   At fixed $R,N$ the first Schur complement leaves $T P$
   plus the bounded terms and the negative return through
   $Q^{-1}$, with $O_{N,R}(1/T)$ error at bounded energies.
   Compressing that result to $P=0$ costs $O_{N,R}(1/T)$.
   This works because $Q,P$ commute and both gaps are at
   least one. Equivalently one can first rotate off the
   $T$ couplings across $Q$ and apply finite-dimensional
   eigenvalue comparison.
2. On $E$, $V$ replaces $avf$ by $awf$ with amplitude $a-f$.
   Every firing output has cost seven and a unique $w$. The
   return with $R^2 N_v$ gives $R^2D$, where
   $D=N_{0v0}+N_{1v1}$. These are exactly the two wrong
   joins of legal windows, so $D=0$ in $E$ gives precisely
   the five alignments of all code strings.
3. There is no mixed return between $V$ and $\Sigma G$ on
   $E$. The output of the $G$ move would have to occupy a
   bad window of the $V$ output. Such a window intersects
   the changed five bits. Check all ten surrounding bits
   on each side of a firing input in $E$. For each bad
   window matching a $G$ target the putative reverse
   leaves a bad window, as checked on these 25 bits.
   Thus the bounded perturbation of $R^2D$ on $E$ is
   independent of $R$. The next compression to $D=0$
   costs $O_N(R^{-2})$.
4. On code strings a $G$ move changes the middle separator
   of one link and touches nothing beyond its eight-bit
   segment. If two emissions have identical outputs, there
   is a clean six-bit run outside both segments on a
   sufficiently long ring. It fixes the common input
   alignment. The changed separator then fixes the link.
   For each emitted string $s$ of eight bits the cost $q_s$
   is positive and independent of both exterior words.
   Checking one whole word on each side, including the
   unchanged separator after the second datum, covers
   all changed windows.

Index the 25 segments $u=x_1\,01\,x_2$ lexicographically.
Let $B_{su}(a)$ sum the amplitudes of moves on $u$ yielding $s$.
Write $L(F)$ for direct compression on these segments. A six-bit
entry $F_{xy}$ at offset $j$ contributes at $(u,u')$ when the two
segments agree outside the window and have strings $x,y$ there.
These logical upper positions are used in the independence
test above. Each window belongs to its recorded phase since
the five good phase sets are disjoint. At first order distinct
alignments cannot be linked by a bounded local move. The
limiting bond in the word basis is therefore
$$
          \Phi(a,F)=L(F)-B(a)^\dagger
                        \operatorname{diag}(1/q_s)B(a).           \tag{3}
$$
It remains to solve (3) for $\widehat h$.

## Solving the bond equations

[verify.py](verify.py) constructs a real rational point $p$
of the variables $(a,F)$ and a block diagonal approximate
right inverse $C$ of the real derivative $J=\Phi'(p)$. Use
the sup norm on real coordinates, with real and imaginary
parts separate, and the induced row-sum norm for linear maps.
The certificate checks by integer arithmetic
$$
 \|\widehat h_0-\Phi(p)\|\le10^{-17},\qquad
 \|C\|\le10^4,\qquad \|I-JC\|\le1/8.
$$
The 325 real output coordinates use 330 real variables.
The 300 imaginary output coordinates use 313 imaginary
variables. At real $p$ the two blocks decouple, including
the sign from complex conjugation in the imaginary block.
The script forms derivatives by differentiating each product
of two moves with the same output $s$.

For $z$ in output coordinates solve by iteration starting at
zero,
$$
             z\longmapsto z+\widehat h-\Phi(p+Cz).
$$
There are at most 90 rows of $B$, each entry summing at
most three amplitudes. Thus the real bilinear product in
the quadratic term has norm at most $2\cdot9\cdot90=1620$,
using $q_s\ge1$. On $\|z\|\le10^{-12}$ the Lipschitz
bound is $1/8+2\cdot1620\cdot10^8\cdot10^{-12}<0.45$.
At zero the image has norm at most $5\cdot10^{-13}+10^{-17}$.
These bounds imply invariance and contraction. Use $p+Cz$
at the unique fixed point in this ball in (2). This proves
the entire neighbourhood (1). Finite approximations can be
made as accurate as desired. The proof uses the exact limit
of the iteration.

## Reproduction and provenance

The [rational compiler](COMPILER.md) generates the complete six-qubit
matrix and checks the limiting bond to a requested precision.

Run in this directory with Python 3.10 or later and NumPy.

```sh
python3 local.py
OPENBLAS_NUM_THREADS=1 python3 verify.py
```

The latter includes the former and takes about one second
locally. [Sample output](checks.txt) includes residual and
inverse error ceilings. NumPy supplies candidate least-squares
solutions and approximate inverses. The program rounds these,
takes a rational correction and checks all bounds from the
resulting integers. Last digits of candidate values can vary
across machines. Run with assertions enabled.

The search varied the six-bit costs subject to constant
return energies, removed moves with mixed returns, and used
a least-squares iteration on the remaining Gram equation
modulo direct terms. Rotating the dominant parent penalty
gave regular numerical solutions. Successive removal and
refitting of small entries reduced the original 455 complex
moves to the supplied 217. The search is unnecessary for
verification.

Codex GPT-6, 2026-12-20. No independent review.
