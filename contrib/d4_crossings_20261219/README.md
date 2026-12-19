# Four-state nearest-neighbor payloads with leading free charges two and three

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
