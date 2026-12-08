# Thirty-two nonresonant leading channels on seven physical states

**[Proved by finite certificates.]** Fix $a=4$, unit express hopping,
ordinary hopping $w=1/2$, unit express termination, and take the same
short rule for the express penalty, data field and imaginary exchange,

$$
     D=(n+1)^2,\qquad e=\chi=D^{-4(n+1)} .
$$

At $n=8,10,12,16,20,24,32$ this one-site translation-invariant
nearest-neighbour seven-state bond has exactly $n$ right-moving and
$n$ left-moving crossings in the selected leading band. Every unordered
momentum-pair sum is distinct modulo $2\pi$. The 32-bit case has
$D=1089$, $e=\chi=1089^{-132}$ and **2,080 distinct sums**. The actual
microscopic weak coefficients are multiplied by $t^{30}/4$.
The equality of the tunable weak coefficients reduces their count,
while their absolute magnitude is extremely small. Every row also
satisfies the trimer scalar-spacing condition at the chemical potential
below. A separate arbitrary-$n$ proof allows the carrier parameters to
vary and uses one fixed exchange-to-field ratio $\pi/3$.
[Seven-state band proof](../d7_fixed_coupling_20261207/CHIRAL.md) ·
[Finite certificates](simple_band.json)

## A smaller scalar error for the truncated rails

Use $F_n=F(n,n)$ in the [scalar selector](../d7_wall_compression_20261207/wall_device/SELECTOR_AUDIT.md).
In its comparison with the infinite arms, the left replacement costs
at most $2D^{-2n-2}$. For the right replacement the spectral parameter
of the already infinite express arm is $E\ge D+a-2$. Every remaining
diagonal denominator is therefore at least $d=D+6$. On the right
one-dimensional path the omitted ordinary and express vertices nearest
the source have distances $n$ and $n+2$, respectively. The difference
of the two diagonal inverses counts closed resolvent walks visiting at
least one such vertex, with nonnegative weights. Visiting the missing
ordinary vertex and returning crosses each of $n$ ordinary bonds twice.
It gains a factor no larger than $w^{2n}$. All other hopping magnitudes
are at most one.

On a uniform infinite unit-hop line at spectral parameter $d>2$, the
Green function is $G_{0k}=r^{|k|}/\sqrt{d^2-4}$, with
$r=(d-\sqrt{d^2-4})/2$. This solves the three-term resolvent recurrence.
The total weight of closed walks visiting vertex $k$ is exactly
$G_{0k}^2/G_{kk}$, by removing that vertex in the Schur complement.
The uniform line majorizes the positive weights on the two physical
arms. Sum the two possible first missing vertices. Both $r$ and
$1/\sqrt{d^2-4}$ are at most $1/(d-1)$. The resulting total target
deficit is bounded by

$$
 B=2D^{-2n-2}+w^{2n}(D+5)^{-2n-1}+(D+5)^{-2n-5}.
$$

Use $\kappa=5B$, $\nu=[2F_n-(n+3)\kappa]/3$, and the physical wall
energy $\lambda^2/U+\nu\tau$, $\tau=t^{28}/4$. The short-gap lower
bound $b_{n-1}=2/[3(D+9)^{2n}]$ follows by averaging the left
continued-fraction bound over the right spectral measure, whose mean
is four. The two-arm source has diagonal energy $D+8$, so
$F_n\ge1/(D+8)$ by convexity of the inverse. These are the same
physical return and short-gap estimate as in the [chiral selector](../d7_fixed_coupling_20261207/CHIRAL.md).

The scalar conditions in fact hold for **every $n\ge8$** on this
$D$ schedule. With $D=(n+1)^2$,
$2b_{n-1}D^{2n}\ge(4/3)e^{-18n/D}>2/15$. Meanwhile
$(5n+4)BD^{2n}\le18/n^3+6/(n4^n)<2/15$. This handles short gaps.
For the other conditions, $B\le4D^{-2n-1}$ and
$2F_n>(20n+12)B$ (use $D+8\le2D$ and $D^{2n}>4(20n+12)$).
These bounds imply $\nu>0$ and both remaining defect inequalities.
Only the scalar comparison has this all-size conclusion for the
particular polynomial penalty and equal weak coefficients used here.

## Counting the crossings at the same physical inputs

On the physical single-head path, let $l_k,c_k$ be the continuants of
the unmodified ordinary and express rails. The terminated express
determinant is $C=c_{n+1}+c_n$ and the full determinant is
$q=C l_n-c_n l_{n-1}$. For the conversion at position $i$ the left
endpoint cofactor is $a_i=w^i l_{n-1-i}$ and the right one is $C a_i$.
This follows by splitting the unique path at the conversion. The
transfer $-T_{ij}$ is the sum over the poles of $q(s)$ of the residues
of $a_i(s)^2[C(-s)a_j(-s)]^2/[q(s)^2q(-s)^2]$. The two diagonal
endpoint cofactors give $F_n$ by the same residue sum with a single
power of each denominator. These formulas follow from the positive
two-carrier resolvent and the product of the two time-domain returns.
[Trimer Green functions](../d7_fixed_coupling_20261207/CHIRAL.md) ·
[Residue method](../d8_arbitrary_chirality_20261207/modular.md)

The verifier constructs these matrices over the rationals and checks
the full literal grid, including $F_n$, at $n=2,3,4$. At every tabulated
size, 2048-bit interval Schur elimination proves
$-(T+T^{\mathsf T})>3eI$. Since the field and current together have
norm at most $3e$, the two endpoint Bloch symbols have opposite definite
signs. Each half of the circle has at least $n$ crossings. The degree
$2n$ of the phase polynomial exhausts the count. At these same rational
inputs, the polynomial of unordered root products has unit derivative
gcd modulo 998244353, certifying simple crossings and distinct pair
sums in characteristic zero. There is no claim of a uniform lower
bound on slopes or angular separations. The rule above certifies a
leading symbol for each row. Establishing the fixed-coupling microscopic
Bragg weight and infrared central charge remains open.

The coordinator derived the scalar majorant and the rational residues
and reused the chiral team's finite-field determinant code. Direct
continued fractions on finite right arms also check the first-visit
bound at nine pairs of lengths and spectral parameters. From the
repository root with python-flint 0.9.0 and SymPy the seven rows take
about half a minute on the local Mac. [Verifier](simple_band.py)

```sh
python3 -B contrib/d7_trimer_translation_20261207/simple_band.py > /tmp/trimer-band.json
cmp /tmp/trimer-band.json contrib/d7_trimer_translation_20261207/simple_band.json
```
