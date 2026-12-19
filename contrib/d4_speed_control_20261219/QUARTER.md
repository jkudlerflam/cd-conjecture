# A wall with source magnitudes one and two

**[Proved, leading band.]** In the four-state wall take the YX
high coefficient down from $1/2$ to $1/4$. Two Pauli
eigenstates in the wrong XY coordinates then suffice for
a signed return. The physical source entries in the first
column have equal magnitude one, and those in the second
have magnitude $r$, before the common multiplier. Below
we prove near-equal speeds through charge six with $r=0$
or $2$ exactly.

## Literal rule

Use the [signed physical rule](../d4_crossings_20261219/SIGNED.md#physical-modification),
including its diagonal rotations $U_x,U_y$, rotated heads,
phases in the eight walks, and wrong XY penalty. Replace
the high YX price by
$$
                    U P_{YX}(I+X\otimes Y)/4 .
$$
Use the [diagonal price and shorter source](SPARSE.md#physical-replacements)
with columns $p_0=p,\ p_1=rq$ given by
$$
             p=(1-i,1+i)^t/2,\qquad q=(1,1)^t/\sqrt2.
$$
Leave $g>0$. For $r>0$ use the [early spectator](../d4_crossings_20261219/EARLY.md),
for $r=0$ one may keep the spectator at order $\lambda^2$.
Use unrestricted rings $(n+4)J$, $J\ge3$, even $n$ with the
same path hypotheses. Send $U\to\infty$ then
$\lambda\downarrow0$ at fixed size before reading the
infinite free active coefficient.

## Exact return

The high kernel is unchanged, with gap at least half
the old bound by termwise comparison. Work before
the diagonal rotations. In the [four-copy calculation](../d4_domain_reader_20261219/JUNCTION.md#reduction)
each wall flip now has coefficient $1/4$ and the two
wall tests together have diagonal $1/2$. If at least
one head touches, use $a=A_x,b=A_y$ with $A_0=0$ and
$A_\pm=1\pm1/2$. Eliminate the two odd middle copies
then the other even copy. This gives
$$
 \begin{aligned}
 u&=\tfrac1{16}[(1/2+a)^{-1}+(1/2+b)^{-1}],&
 h&=3/2+a+b-u,\\
 f&=u^2/(h^2-1/4),& d&=3/2-u-fh,\\
 G&=[dI+(X+fY)/2]^{-1}.
 \end{aligned}
$$
For no contact the odd middle cost is $1/2$, so at
exterior sign $s=\pm1$ one obtains
$$
            G_s=[5I/4+X/2-s(X+Y)/(4\sqrt2)]^{-1}.
$$
The matrix elements of $I,X,Y$ with input $p$ and
output $p$ or $\sqrt2 q$ are respectively $(1,0,1)$
and $(1,1,1)$. Thus all relevant entries are real.
At no contact they give **exactly** $1$ and
$4/7+s\sqrt2/7$, respectively. In particular the
selected wall has no exterior term. The off-diagonal
one has the same spectator form as in
[the signed proof](../d4_crossings_20261219/SIGNED.md#why-the-exterior-term-is-harmless-at-this-order).
Consequently it drops out of the active answer by the
same two spectator-parity tests and scalar return.

Write $d_p,d_q$ for the joint determinants at the
two normalized outputs, using the exterior average.
[Fraction arithmetic](quarter.py) gives
$$
 d_p\simeq 7.98078\,10^{-7}>0,\qquad
 d_q\simeq-2.46046\,10^{-7}<0 .
$$
Thus use (13) with $\eta=-r^2d_q/d_p$ and the
[spin normalization](../d4_crossings_20261219/TWO_BLOCKS.md#reference-on-the-suffix)
$-2(-1)^{n/2}d_p$. The single-column case also works
with the [late tie](TIED.md) using this new normalization,
because every source return outside the selected wall
is then zero. At $r=2$ one has precisely
$$
       \eta=1639113065637229523841/1329162064729852392589 .
$$
This rational number is an output of the two-site
inverse. No coefficient with this ratio is needed
on the physical bond.
## Simpler controls at charges four through six

**[Computer-assisted proof.]** For $n=8,10,12$ the
[locally independent crossings and speed prescription](README.md#local-inverse)
hold also with the following parameters. All the original
target polynomials, limits and free chiral counts $n/2$
are retained. Use $e=1$ and the [new dyadic centers](quarter.json)
in the original order and units, with $h_{00}=1$.

| $n$ | $r$ | $\mu$ | comparison slope | free coordinates |
|---:|---:|---:|---:|---|
| 8 | 0 | 1951/1000 | 19/1000 | $h_{01},h_{11},M,F$ |
| 10 | 2 | 333/200 | 11/1000 | $h_{01},h_{10},h_{11},M,g$ |
| 12 | 2 | 3359/2000 | 7/1000 | $h_{01},h_{10},h_{11},M,F,g$ |

At eight bits $h_{10}=-1$ throughout and $g=1$.
At ten bits $F=0$. Use no additional data term in this
inverse statement. Thus the search uses $n/2$ independent
real controls besides the two scales. There are 17
reversible pairs at eight bits and 19 at ten and twelve,
with eight diagonal positions and a separate group field
when present. In particular the wall sources are simpler
while the walk coordinates still require high precision.
The $U/2$ exchange relative to the unit hop is unchanged
under shifts, telescoping and rescaling. The smaller joint
determinant also costs active speed at a given transfer.

The [verifier](quarter_inverse.py) runs the same
[analytic and interval certificate](INVERSE.md), changing
only the inputs and the differentiated coordinates.
The new wall ratio is fixed and less than two, and
$g>0.001$ throughout the verification neighborhoods.
All coefficient, slope, ground isolation, trace and
forward inverse norm tests pass with exactly the old
bounds. The same contraction in radius $10^{-410}$ and
real analytic local inverse follow. Splitting the
prescribed multiple roots therefore gives simple
crossings with speed ratio arbitrarily close to one
from above. This establishes finite members only.

## Checks

Run `python3 quarter.py` and `python3 quarter_inverse.py`
with [the listed dependencies](requirements.txt) in
this folder, about 20 seconds in total. The
[local test](quarter.txt) also compares the two
wall columns with a direct six-site inversion at
all four contact patterns. [Inverse output](quarter_inverse.txt).
Codex GPT-6, 2026-12-19. No independent review.
