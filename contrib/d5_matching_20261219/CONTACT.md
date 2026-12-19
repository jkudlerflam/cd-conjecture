# Removing the double-contact shift with a virtual trimer

## Result

**[Proved, fixed rings, iterated limits.]** On the same
five physical letters as the [ordinary walk](WALK.md) the
following two nearest-neighbor, one-site invariant Hermitian
bonds implement bulk hops $s i\to j t$ with amplitudes
$D_{si,jt}$ and adjoints. Here $s,t$ are species and $i,j$
bits. The hopping preserves every long and short marker in
the respective selected space.

1. With $0BBAA1$ and both matched short markers retained,
   the table is arbitrary subject to the two-by-two block
   $D_{Ai,jB}$ having rank at most one.
2. With only $0BA0,1BA1$ retained as markers, the table is
   arbitrary. In particular this includes the full
   [edge read](../edge_readout_20261219/README.md#specification).

Data and singleton letters remain available in both cases.
There are specified additional contact terms. With one mobile
head between markers these give scalar endpoint costs at
fixed records, as detailed below. There is no pair release,
spacing theorem or CFT claim here. In particular one cannot
assume the second table on the first word space.

## The two choices of prices

Use [the complex source](WALK.md#a-family-converging-to-constant-bulk-amplitudes).
Let $a$ be the cost on $BW$ and keep $b_0=1/8$ on $WA$.
In the formulas for $p_{BB},p_{AA}$ replace the two occurrences
of $2-1/(4r)$ by $u_B,u_A$, respectively.
Let $\eta>0$ be small and use this schedule.
$$
\begin{array}{c|c|c|c|c}
 & a & x_* & u_A & u_B\\\hline
 1&1/8&2&7/18+\eta&4-1/(2r)-u_A\\
 2&1&2\mathrm i&7/18+\eta&\eta
\end{array}                                                       \tag{4}
$$
Take $U\to\infty$, $M\to\infty$, $r\downarrow1$, then
$\eta\downarrow0$, on rings of length at least five.

Here are the changes for the unequal costs in case 2.
Use $Q_j=1+js+j^2$, $s=r+1/r$, $z=Q_a/(2x_*)$,
$b=b_0-\mathrm i$,
$\chi=(x_*-a-\mathrm i)/(z-a+\mathrm i)$, $k=b+\chi\bar b$.
Use the smaller-modulus root of $u^2+ku+\chi Q_{b_0}/2=0$.
Keep $y_*=u+b$ and use $w=\overline{Q_{b_0}/(2u)}+b$.
The B row of $L$ is $(x_*,\bar z)$. The carrier counterterms
are $l_B=a/2,\ r_A=(s-b_0)/2+y_*+\bar w$. The squares are
$$
 c_B^2=\frac{Q_{b_0}}{4(Q_{b_0}/2-|u|^2)},\qquad
 c_A^2=\frac{1}{4(1/2-|z|^2/Q_a)} .
$$
All other rows are unchanged. The off-diagonal proof uses
$x_*z=Q_a/2$ in the left B test, the right A test with
$b_0$ throughout, and the same identity
$(x_*-a-\mathrm i)\bar w+(z-a+\mathrm i)y_*=0$ in the
joint test. Thus both schedules have the diagonal (2) of
the [original reduction](README.md#eliminating-the-auxiliary-state)
with oriented costs. The two mixed dimer prices remain
$s/4-1/s>0$.

For clarity, at $r=1$ the BBA and BAA prices are
$1/2+u_B-1/(1+a)$ and $1/2+u_A-1/(1+b_0)$.
Thus just BAA costs $\eta$ in case 1 and both cost
$\eta$ in case 2. The long marker price at $r=1$ is zero
or $2\eta$ respectively. Case 1 still pins the long guards
at $r>1$ by the same two derivatives as before. At
$r=1,\eta=0$ direct bounds on the remaining prices are
as follows.

| Case | BB | AA | extra B | extra A |
|---|---:|---:|---:|---:|
| 1 | $>16$ | $>.06$ | $>13$ | $>.31$ |
| 2 | $>1.5$ | $>.18$ | $>.27$ | $>.41$ |

For case 1 use the [previous root disk](WALK.md).
For case 2 the disk of radius $10^{-6}$ around
$-.200303+.715540\mathrm i$ works. At its center the
polynomial residual is below $8\,10^{-7}$, the derivative
modulus exceeds $1.55$ and the root product modulus is
above $.89$. This also verifies the nonzero denominators
in the walk recipe, with $v_A(B,1)\to\mathrm i/2$ and
$\Re v_B(1,A)>.82$ near one in case 2. The strict
inequalities persist at small fixed $\eta$ and sufficiently
close $r>1$, giving precisely the two indicated kernels
of the $M$ coefficient. In case 2 no long marker is
available even with the correct exterior bits.

## Adding the trimer paths

Write
$$
       D_{Ai,jB}=D^A_{ij}+D^B_{ij},\qquad
       D^s_{ij}=\alpha_i^s\overline{\beta_j^s}
$$
with the B summand identically absent in case 1.
A sum of two such terms always suffices by the two columns.
Modify the [ordinary walk prescription](WALK.md#a-local-prescription-for-bulk-entries)
as follows. In the numerator of $l_{ijB}$ replace
$D_{Ai,jB}$ by $D^B_{ij}$. In the numerator of $r_{Aij}$
use $D^A_{ij}$. Use the new $l,r$ also in the compensation
of the direct entries, keeping the first term $D$ there
unchanged. Add to the physical bond
$$
 \sqrt{M\eta}\sum_{s}
 \left(|ss\rangle\left(\sum_i\alpha_i^s\langle A i|
                          +\sum_j\beta_j^s\langle j B|\right)
                           +\mathrm{h.c.}\right).                \tag{5}
$$
Only A occurs in this sum for case 1. Thus at most four
reversible pairs per trimer channel and one more small
parameter suffice. The high hierarchy and the fine ratios
of the other bond entries remain requirements.

The $U$ elimination just compresses (5) to words with no
$AB$ and no W. It has zero compression to the next kernel.
Indeed writing $AA$ or $BB$ creates at least an equal pair.
For $AA$ to complete a legal long marker the two previous
letters would have to be BB. Before the move the input
would have had BBA ending before a bit or BB ending before
a bit. Both are impossible. The reflected argument works
for BB. This argument also rules out a new long run with
incorrect guards. A reverse from a long run in case 1
can only remove $AA$, leaving BBA or BB before a bit.
Thus even if all guard requirements are dropped (5)
creates a run defect from the kernel. In particular the
possibly very small denominator of an isolated guard
mismatch is never sampled.

Eliminate at order $M$ with (5) of size $\sqrt{M\eta}$.
The surviving new term is minus $\eta$ times the return
through the inverse of (2) on its complement. Cross terms
with bounded moves disappear. After $r\downarrow1$ one
may use the constant run costs in (4) on these images.
At $\eta\downarrow0$ only BAA in case 1 and BAA or BBA
in case 2 can contribute. The long run of price $2\eta$
in case 2 is inaccessible by the argument just given.
An image with just the BAA defect has necessarily changed
the last two sites of that run to AA. Indeed (5) can
create only equal pairs from case 2, and the reverse
on an intact long run in case 1 leaves an expensive
defect. A created BB in case 2 can only lie in the
BBA mirror image. The same test on the returning step
fixes its bond. The unchanged exterior of this bond
must be B and a bit for BAA, a bit and A for BBA.

Consequently the additional term in the limiting compression
is exactly the following negative square on each bond,
compressed to permitted words. Use
$$
 |g_s\rangle=\sum_i\overline{\alpha_i^s}|A i\rangle+
                    \sum_j\overline{\beta_j^s}|j B\rangle .
$$

* With B immediately before and a bit immediately after the
  bond add $-|g_A\rangle\langle g_A|$.
* In case 2 with a bit before and A after the bond add
  $-|g_B\rangle\langle g_B|$.

For $A i\to j B$ the modified direct prescription gives
$D_{Ai,jB}-D^B_{ij}[x=B]-D^A_{ij}[y=A]$ for exterior
letters $x,y$ on allowed transitions. The squares subtract
$D^A$ precisely for the left contact alone and $D^B$ for
the right alone. All three contact amplitudes, **including
the double one**, therefore vanish. Other species blocks
obey the previous rule (3). The terms of the squares that
do not change the carrier position preserve every marker.
They act on a dimer guard by just a diagonal price because
of the equality test. Between two isolated carriers they
can also mix bits. This proves the hopping assertions.

## Independent endpoint costs

In case 2 the full symmetric flip block
$D_{Ai,jB}=g[ j=1-i]$ for real $g$ admits
$$
 \alpha^A=l(1,1),\quad \beta^A=\frac{g}{2l}(1,1),\qquad
 \alpha^B=-\frac{g}{2h}(1,-1),\quad \beta^B=h(1,-1)
$$
for any $l,h>0$. Use the other three rows of the
[edge table](../edge_readout_20261219/README.md#specification)
unchanged, with no additional low terms. In a layout of
dimers with distinct guard sites, at least one interior bit
per gap and at most one singleton per gap, the return
squares give a constant $-l^2-h^2$ per dimer plus
$l^2$ at cut zero and $h^2$ at the last cut of each
occupied gap. Indeed on $BA i$ the A square pays $-l^2$
unless the site just past $i$ is occupied by the head.
The B square on $i BA$ pays $-h^2$ unless the site
preceding $i$ is occupied. The other two diagonal blocks
need two singleton carriers on the same gap. This sector
is invariant under the limiting operator. A carrier cannot
pass a guard since the only step onto that guard would
change the adjacent run. These scalar potentials are
independent of the matched records. The far species turns
and the initial occupation are separate requirements.

Run `python3 contact.py` here, about a second, standard
library. The [script](contact.py) uses the parameterized
[price calculation](walking.py), then enumerates literal
intermediate words and all projected returns through nine
sites up to rotation, testing the bonds, run types and
conditional squares at unit real entries. The
[output](contact.txt) counts changes to the marker mask
from those squares **before** cancellation by the walk.
Also run `python3 endpoints.py` for the
[full cancellation check](endpoints.py) in exact rationals
at $g=1/5,l=2/3,h=3/7$ through six bits, about two
seconds ([counts](endpoints.txt)). This includes nominally
zero bulk entries of the flip block, whose individual
contact subtractions need not vanish.
Codex GPT-6, 2026-12-19. No independent review.
