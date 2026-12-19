# Four-state nearest-neighbor payloads with leading free charges two through six

A [twelve-bit signed channel](TWELVE.md) reaches
**leading free charge six** in period 16 with a group
field. The smallest speed is about $2.62\times10^{-72}$.
It uses [first-order spectator splitting](EARLY.md).
A [second twelve-bit point](ONE_TWELVE.md) reaches
the same charge without the group field, at the
cost of a correlated axis and source change.

A [ten-bit signed channel](TEN.md) gives **leading free
charge five** in period 14, without a group field. Its
smallest normalized speed is about $1.64\times10^{-49}$.

The [eight-bit certificate](#eight-bits-and-leading-charge-four)
exceeds $d-1$ in the leading free band. Its field and
coupling precisions matter. No interacting CFT is proved.

A [field-free eight-bit example](FIXED_EIGHT.md) keeps
19 reversible pairs and ties two walk amplitudes.
It uses a weak-scale-dependent source phase.

**[Computer-assisted proof, finite members.]** Use the
[asymmetric four-state bond](../d4_domain_reader_20261219/ASYMMETRIC.md)
at the parameters below. For $L=(n+4)J,\ J\ge3$, take its
high limit $U\to\infty$ first, followed by $\lambda\downarrow0$
at fixed length. Unrestricted selection leaves $n$ bits per
$n+4$ sites in the order-one ground multiplet. Its first
data splitting at order $\lambda^2$ is a free Majorana
chain with $n$ simple crossings of each slope sign.
It has chiral Virasoro charges $c_L=c_R=n/2$.
Both members have $d=4$ physically. A growing count at
fixed dimension, or fixed-coupling infrared criticality,
does not follow from these finite certificates.

| $n$ | $h_{00},h_{01},h_{10},h_{11}$ | $m$ | $\mu$ | comparison slope $s$ | leading $c$ |
|---:|---|---:|---:|---:|---:|
| 4 | 33, 32, −23, 48 | −13 | 56 | 4 | 2 |
| 6 | −20000000000, 7826249168, −5599655222, −7981167038 | 11302450210 | 23500000000 | 660000000 | 3 |

Use $e=1$. The 4-bit example has simple integer walk
amplitudes. The 6-bit example was found by tuning the
crossing polynomial, with many digits kept in their ratios.
All checks are strict, giving an open neighborhood of
each walk, mass and price. Its size is not estimated here.
The actual model keeps a high hierarchy and an emergent
small transfer. With the [matrix-unit counting convention](../d4_domain_reader_20261219/JUNCTION.md#physical-bond)
it has 19 reversible pairs and eight diagonal entries.
The extended family including $e$ has eight controls
after fixing the overall scale. In particular the high
wrong-pair exchange relative to the first ordinary walk
is $U/(2|h_{00}|)$ after removing irrelevant shifts.
A main benefit of the smaller-tape member is simplicity,
even though its leading count is lower.

## Exact model and payload

Use [bond (14)](../d4_domain_reader_20261219/JUNCTION.md)
on $X_0,X_1,Y_0,Y_1$, a one-site translation-invariant
Hermitian nearest-neighbor interaction. Only the values
in the table replace parameters of the earlier model.
The four physical forward walk rows in
[the eight-move table](../d4_domain_reader_20261219/ASYMMETRIC.md#eight-reversible-moves)
have columns $s=0,1$ given by
$$
  (-h_{00},h_{11}),\quad (h_{10},h_{01}),\quad
  (h_{00},h_{11}),\quad (h_{10},-h_{01}).
$$
Include their adjoints. In the prefix gauge the forward
species matrix across bit $i$ has entries $h_{ss}$ on the
diagonal and $h_{st}\alpha_i$ off it, with
$\alpha_i=Z_{<i}X_i$. Eigenspaces and labels refer to
tape data only after the high projection.

Apply the [asymmetric Clifford argument](../d4_domain_reader_20261219/ASYMMETRIC.md#why-the-payload-calculation-survives).
It works for all $n$ with a simple lowest root of the
path determinant below, invertible $h$ and a nonzero
left species-zero ground weight. Both end turns
anticommute with all vector directions. Thus individual
virtual excitations contribute only a scalar and
two neighboring excitations give the [quadratic
coefficient (17)](../d4_domain_reader_20261219/PAYLOAD.md#the-first-nonconstant-coefficient)
with $B=\int f_n(\tau) f_0(\tau)^t d\tau$. No reflection
of an individual tape is used. For the spectator weights
$1-p_i$ every path position has positive probability by
invertibility and strict subpath lowering. Indeed the
ground amplitude propagates by the invertible hops and
the definite inverse blocks of the proper suffixes.
Thus the bidiagonal spectator matrix has strictly positive
diagonal at even length and gaps those modes.

## Terminal polynomials

Here is the algorithm used in [the verifier](cross.py).
The optional argument $F$ is a group field $+F$ on X
and $-F$ on Y. It is zero for both members above. A wall
and a head each see zero field, so the remaining $k$ bits
at head position $j$ cost $F(2j-k)$. Write
$y=z-F(2j-k)$, and use $h=\left(\begin{smallmatrix}
u&v\\w&r\end{smallmatrix}\right)$, $\delta=\det h$.
The terminal resolvent after adding that position is
$$
    \frac{a+bZ_c+\sum_i V_i \Gamma_i}{D},\qquad
             \Gamma_i=X_c\alpha_i.
$$
Start the first position with $D=y^2-m^2,a=y,b=m$,
empty $V$, preceding denominator $D_-=1$.
For a new position form
$$
\begin{aligned}
  p&=u^2(a+b)+v^2(a-b),& q&=w^2(a+b)+r^2(a-b),\\
  P&=(p+q)/2,& Q&=(p-q)/2,\quad R=uw(a+b)+vr(a-b),\\
  D'&=(y^2-m^2)D-2(yP+mQ)+\delta^2 D_-,\\
  a'&=yD-P,\quad b'=mD+Q,& V'&=(\delta V,R).
\end{aligned}
$$
These are simultaneous updates, with $D$ becoming the
next $D_-$. The reverse sweep uses $h^t$ and reversed
positions and restores the original edge indexing.
Indeed sandwiching the old numerator by the forward hop
and its transpose gives $P,Q,R$ on the scalar, mass and
new edge, and scales the old edges by $\delta$.
The determinant of the two by two part scales by
$\delta^2$. Using $a^2-b^2-\|V\|^2=D D_-$ gives the
displayed Schur determinant step and the same identity
for the next row. Each sign of a nonzero Clifford vector
has multiplicity $2^k$. Thus the full path determinant
on $k$ bits is $D^{2^k}$ by multiplication of Schur
determinants.

For each other length $k$ the script evaluates these
recurrences in rationals at $z=-\mu-s(k+4)$, checking
$D>0,a<0$ at every prefix. This makes every terminal
inverse and hence every Schur pivot negative definite.
Once
$$
   |m|+\lfloor 2\|h\|_F\rfloor+1+k|F|<\mu+s(k+4),
$$
the row norm estimate suffices for this and all larger
$k$ since $s>|F|$. The tail starts at 21 and 49
respectively. For the chosen path the lowest root $E$
satisfies $E+\mu<-s(n+4)$. This proves strict selection
including the uniform groups, of energy per site at least
$-|F|$, and the other wall state costing one extra unit.

## Recovering orientations without exponential-size matrices

Let $r(z)=(b,V)$ at a terminal. The degree $2n+2$ final
polynomial has that many disjoint real sign brackets in
the calculation. Thus all roots are simple. The two
boundary amplitudes squared are $p=2a(E)/D'(E)$, where
the prime now means a derivative. Their directions are
$r(E)/a(E)$, by the terminal residue. In particular the
species-zero weights are half $p$ times one plus the
first direction component. All are checked positive.

For clarity, represent a spin rotation by its orthogonal
action on $Z_c,\Gamma_1,\ldots,\Gamma_n$. If its frame
matrix is $T$ and first column $u$, transport through a
scalar plus vector $a+\gamma(v)$ as follows. Set
$w=v-(u\cdot v)u,\ t=a+u\cdot v,\ d=t^2+w^tw$.
Left multiply $T$ by
$$
    I+\frac{2}{d}\left[t(wu^t-uw^t)-ww^t-(w^tw)uu^t\right].
$$
This is conjugation by the normalized rotor
$t+\gamma(w)\gamma(u)$ from the [common-coordinate
argument](../d4_domain_reader_20261219/PAYLOAD.md#a-common-real-coordinate-system).
Start with the identity through scalar one plus the
left terminal direction. Then propagate to the right using
each hop and the new suffix terminal inverse at $E$.
Overall scalar factors have no effect on conjugation.
To factor $h$, take $(p,q)=(h_{00}+h_{11},h_{10}-h_{01})$,
or $(1,0)$ when both zero. The rotation with first column
$(p,q)^t$ up to normalization times a symmetric matrix
gives $h$, by multiplying by the transposed rotation
first. Apply the symmetric part by the above rule, and
the rotation as twice its angle in the first and fresh
edge axes. This uses $Z_c,\Gamma_i$ represented by $Z,X$
on this two-generator algebra.

At each end the spectral coefficients of $f$ at the
excited roots $x$ are $p$ times the last $n$ components
of $T^t r(x)/D'(x)$. This is the projected heat formula
since $W^\dagger\Gamma_iY_c W=i\alpha_i$ at species-zero
inclusion $W$. Pair the two ends with denominators
$x+y-2E$ to obtain the required real $B$.

## Crossing count and reproduction

Set $S=(B+B^t)/2,\ A=(B-B^t)/2$. After removing a common
factor, the Bloch matrix at $\cos k\ne0$ is
$t S+i A$ up to sign conventions, $t=\tan k$.
The determinant is a real even polynomial of degree at
most $n$ by transposition. For four bits it has signs
$+,-,+$ at $0,1,10$. For six bits it has signs
$-,+,-,+$ at $0,1/2,2,100$. Thus it has at least $n$
distinct real roots including their negatives. This
exhausts the degree, forces simplicity and excludes
$\cos k=0$ zeros. Each simple root gives a one-dimensional
kernel with nonzero derivative, once per half period.
The partner shifted by $\pi$ has opposite slope, giving
the stated free charges by counting real Majoranas.

Run `python3 cross.py` in this directory with
[python-flint](requirements.txt), tested on 0.9.0 in
under one second. [Output](cross.txt). FLINT integers
and rationals check the competing prefixes. The final
walk polynomials use exact integer arithmetic including
checks on all halvings. Complex-root approximations only
locate the brackets. Real endpoint signs, rotations,
residues and Bloch determinants use 640-bit Arb interval
arithmetic, with strict assertions on the intervals.
Printed decimals are approximate summaries.
Codex GPT-6, 2026-12-19. No independent review.

## Eight bits and leading charge four

**[Computer-assisted proof, finite member.]** In the
same four-state nearest-neighbor construction use
$L=12J,\ J\ge3$, $e=1$ and **include the group field**
$F(N_X-N_Y)$, distributed evenly on adjacent bonds.
Each group has two physical letters. Take exactly
$$
\begin{aligned}
 h&=\begin{pmatrix}
 1526091999276625754690&431261877792355850096\\
 -695611909834955363208&938420462749198644924
 \end{pmatrix},\\
 m&=347022230954371541878,\qquad
 F=5544656555893564057,\qquad
 \mu=2460000000000000000000,\\
 s&=29180000000000000000.
\end{aligned}
$$
Here $s$ is only a comparison slope. The field adds
one real control, or two site projectors on the X letters
after subtracting a constant. It commutes with all group
pattern tests. Its value in each path is the scalar
diagonal used in the recurrence, which preserves every
Clifford elimination, including in the presence of both
terminal turns. In the spectator calculation the internal
weights remain positive by the same invertibility argument.
The other physical terms are as above. In particular
the coefficients have **not** been rounded to a few
significant digits. The real walk magnitudes are within
a factor four, while the field is much smaller, and the
high scale and the prescribed precision remain serious
costs. The high limit is taken before the small-$\lambda$
limit at fixed length.

The same [verifier](cross.py) checks the exact competing
prefixes below length 73 except the chosen length eight
and uses the row bound thereafter. It gives signs
$+,-,+,-,+$ at
$$
                  t=0,\quad 2/5,\quad 1,\quad 5/2,\quad 20.
$$
The determinant therefore has eight simple real roots.
Including the two momenta per tangent gives **eight**
real slopes of each sign. Thus the leading free band
has $c_L=c_R=4>3=d-1$. The additional field is essential
to the specification of this witness. Existence of
arbitrary such counts, stability of the interacting band
at fixed couplings and microscopic Virasoro charge are
all separate open questions. [Numerical printout](cross.txt).

## Direct power check

A second [implementation](direct.py) checks the four
members $n=2,4,6,8$ without using the terminal recurrences
or plane rotations to produce its matrix. Run `python3 direct.py`
with the same dependencies in about one second.
[Output](direct.txt). Both implementations are by the
same author. This test shares the root bracketing and
final sign test with the first, and concerns the payload
transfer after selection.

For each incoming position and species, multiply by the
literal walk on the left. Each block is an integer sum
of ordered words in the $\alpha_i$. A fresh left factor
toggles its bit in the word with the sign given by the
number of lower indices. These words are orthonormal
in normalized trace, as their bit-flip patterns differ.
Thus the empty-word coefficients give all power traces
divided by $2^n$. Newton identities give a trial monic
polynomial of degree $2(n+1)$. The script checks directly
that this polynomial of the matrix annihilates both
species at position zero. These columns generate the
whole path by repeated hopping since the hops are
invertible. The simple real roots then give projections
by polynomial division and the derivative, as in the
[two-bit certificate](../d4_domain_reader_20261219/ASYMMETRIC.md#spacing-and-arithmetic-certificate).
All powers through the required degree are retained on
the terminal blocks.

For each excited projector and each terminal take the
normalized trace against $\alpha_i$ of
$V^\dagger P_{\rm exc}^{jj}(Y_c/i_{\rm im})V$,
where $V$ is the block of the ground projector from
the initial species-zero column to that terminal.
This is an inner product of word coefficients, moving
$\alpha_i$ to the right of $V$ on the bra side.
The script checks that the diagonal terminal blocks
use words of length at most one. After multiplying
the two profiles with the inverse gap sums, divide by
the square of the initial species-zero weight. Every
ball entry overlaps the first calculation and all
determinant signs repeat.

## How much coefficient precision is needed

The [uniform perturbation proof](RADII.md) brackets the largest
relative box preserving these leading counts at the three
specified points. The guaranteed radii for independent
variations of walk, mass, price and any nonzero group field
are $9\,10^{-6},2\,10^{-12},2\,10^{-21}$ respectively.
Explicit nearby changes already reduce the count at
$1.03\,10^{-5},2.1\,10^{-12},2.12\,10^{-21}$. This concerns
the prescribed contact and hierarchy throughout.

## Uniform local reduction

The [high-scale circuit](LOCAL.md) replaces the fixed-length
high elimination by local inequalities valid at finite
couplings and uniform in length. The per-site remainder in
the lower comparison is $O(\sqrt{\lambda/U}+U^{-1})$.
High faults keep a positive price of order $U$.

A [bounded-range decomposition](CELLS.md) of the order-one
walk then gives a positive local price on all sites outside
good cells, including on gaps of unbounded length.

The [full-space comparison](BLOCKS.md) retains the free
spin operator on good cells while pricing the rest. Its
per-site error is $O(\lambda^3+\sqrt{\lambda/U}+1/U)$,
one order smaller than the leading data scale when
$U\ge\lambda^{-5}$.

At fixed sufficiently separated couplings, [physical wall
order](ORDER.md) survives, with period $n+4$, a constant
incompatible-ring cost and exponentially accurate momentum
copies. This includes period twelve in the eight-bit model.

The [unrestricted thermal and finite-size comparison](MATCHING.md)
gives the physical free energy drop for
$\sqrt\lambda\ll T/\lambda^2\ll1$ and rescaled low
levels for $J^2\lambda\to0$, when $U\ge\lambda^{-5}$.
The spin reference uses its actual velocities and twists.

For the same examples the [physical entropy proof](ENTROPY.md)
gives $(n/6+o(1))\log\ell$ on $(n+4)\ell$ consecutive
sites in a moving ground-state window. In particular the
coefficient at eight bits is $4/3$.

A separate [common-speed example](EQUAL.md) sets
three walk amplitudes, mass and price to small integers
and tunes the remaining amplitude. It gives $c_L=c_R=2$
with all velocities equal in magnitude in the leading band.

A [second wall channel](SECOND.md) admits a second
positive time weight in the transfer. An explicit four-bit
transition from two to one units of leading charge
has a quadratic touching at its boundary.

A [signed second wall channel](SIGNED.md) supplies
every weight $1-\eta e^{-g s}$ with $\eta\ge0$,
$g>0$. It uses an earlier spectator gap to remove
the extra term on the ordinary bits. The change
permits opposite signs in the transfer kernel.

A [group selection rule](SCALES.md) sharpens the
full-space error to $O(\lambda^3+U^{-1})$ per site and
improves the sufficient high scale for the spectral,
thermal and entropy windows to $U\ge\lambda^{-3}$.

[Fixed-coupling wall order](WALLS.md) also holds
for both two-label modifications, including periods
14 and 16 for the ten- and twelve-bit examples.

The [two-label spin comparison](TWO_BLOCKS.md) gives
[physical thermal and entropy windows](TWO_LIMITS.md).
On $14\ell$ and $16\ell$ physical sites respectively
the ten- and twelve-bit ground examples give logarithmic
coefficients $5/3$ and $2$ for $1\ll\ell\ll\lambda^{-1/2}$
with early spectator splitting and $U\ge\lambda^{-3}$.

The [signed tolerance certificates](SIGNED_RADII.md)
bound the worst-case relative boxes around the ten-
and twelve-bit inputs at about $4.10\,10^{-35}$ and
$2.07\,10^{-55}$, respectively. Independent changes
include both the wall gap and the source amplitude.

Near the [quadratic touching](MERGER.md) of the
positive model a [physical entropy crossover](MERGER_ENTROPY.md)
gives the logarithm of the product of interval length
and shrinking momentum width once the two steps
can be resolved. At the touching the coefficient is
$1/3$ and the scaled free energy drop starts as
$u^{3/2}$.

Adding an [opposite source](OPPOSITE.md) to tune
the endpoint prices necessarily couples both data
bits around an interior head in this class.

A [correlated rotation of the high tests](TILT.md)
adds a tunable rank-one term to the signed transfer
using the same four states and matrix-unit support.

A [single varying axis](ONE_AXIS.md) improves the
remainder for that change. The positive family admits
[fixed axes](FIXED_AXES.md) even with just 19 reversible
pairs. All three modifications have [physical wall
order and thermodynamic comparisons](AXIS_LIMITS.md)
under the indicated scale and path hypotheses.

At zero species mass the two ends [miss the same
Majorana](MASS.md), for every group field. The exterior
term has an explicit determinant test in that case.

The [Bézout formula](BEZOUT.md) uses just the lowest
spectral root for the transfer and handles repeated
excited levels with two positive systems per channel.

The [multiplicity classification](DOUBLE.md) handles all
levels from three bits on for nonmonomial hops. A
[doubled ground space](DOUBLE_CELL.md) is selectable at
every such length. Its first wall contact leaves a tensor
multiplicity of at least $2^{n-1}$ per cell.
