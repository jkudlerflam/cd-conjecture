# A mobile two-state boundary and an entangled wall on four states

**[Proved, fixed-ring spectral reduction.]** A one-site
translation-invariant nearest-neighbour bond on exactly
four physical letters $X_0,X_1,Y_0,Y_1$ admits the
following description after one high penalty.

* Every nonuniform low sector consists of entangled walls
  at fixed bonds. Each interval contains exactly one
  mobile head of two possible species and arbitrary data.
  A tape of $n$ bits costs $n+4$ physical sites, including
  its wall. Uniform group sectors are retained.
* Each hop implements the entire [bit-changing read
  table](../edge_readout_20261219/README.md#specification).
  The order of the data and all hopping signs are explicit.
  No wall, head or tape choice is imposed externally.
* With the read turned off, a wall price selects any desired
  data length with polynomial precision in the leading
  operator, leaving the data and both head states free.

This addresses wall selection and mobility at $d=4$ beyond
the [single-species selector](../d4_boundary_20261219/README.md).
The two groups are parts of the physical alphabet. There
is no extra vacancy, marker or sublattice label. The
effective paths are separate. Intercell coupling and
a growing central charge remain open here.

## Physical interaction

Group names such as YX denote the full two-site sector.
Let $P_{YX}$ be its projector and use
$$
 H_s=X_s Y_{1-s},\qquad
 |\phi\rangle=(|Y_0X_0\rangle+|Y_1X_1\rangle)/\sqrt2,\qquad
 D=P_{YX}-|\phi\rangle\langle\phi|
       +\sum_{s=0,1}|X_sY_s\rangle\langle X_sY_s|.
$$
Sum $U D+\mu P_{YX}+K$ on every bond of a ring of length
at least four. In $K$ use the following rows for $s=0,1$
with their adjoints. All couplings are real and $w>0$.
$$
\begin{array}{cc|r}
\mathrm{in}&\mathrm{out}&\mathrm{amplitude}\\\hline
 H_s & X_{1-s}X_s &(1-2s)w\\
 H_s & X_{1-s}X_{1-s} &g\\
 Y_{1-s}Y_s & H_s &-w\\
 Y_{1-s}Y_{1-s} & H_{1-s} &(1-2s)g
\end{array}                                                       \tag{1}
$$
Generically this uses nine reversible pairs and six
diagonal bond entries, with three real controls after
setting $w=1$. The Bell exchange and the first row at
$s=0$ both change both letters. Their magnitude ratio
$U/(2w)$ is invariant under a constant, a telescoping
bond gradient and a common rescaling. The high penalty
is a genuine hierarchy.

## Low words

Write $P$ for the kernel of the sum of $D$. Every $D$
preserves the pattern of groups. At every YX bond it
requires the state $\phi$, so these disjoint pairs must
factor out. A group run of length one is impossible.
Indeed it gives XYX or YXY and the reduced state on the
shared site of the YX pair is maximally mixed. The adjacent
XY equality test has expectation $1/2$ for any state on
the other site. In all remaining patterns the tests
have disjoint supports and are sufficient.

In fact the sum has a gap at least $1-1/\sqrt2$ above
its kernel, uniformly in length. Patterns with no length-one
run have commuting disjoint tests. On a forbidden triple
the two allowed projections $p$ on YX and $q$ on XY obey
$p q p=p/2$. Then $p+q\le(1+1/\sqrt2)I$, for example by
bounding the Gram matrix of the two inclusion maps from
their ranges. The two penalties alone give the bound.

Thus for fixed $w,g,\mu,L$ as $U\to\infty$ the lowest
$\dim P$ levels are the spectrum of the compression of
the remaining bond sum up to $O_L(U^{-1})$. The joint
spectral projection converges to $P$. This follows by
inverting the complement at bounded energy, with off-block
couplings bounded at fixed length. No claim of a volume
independent error in total energy is required.

## Path identification

Represent each cell from its initial YX bond up to the
next such bond by
$$
 |\phi\rangle\
 X_{b_1}\cdots X_{b_j}\ H_s\
 Y_{b_{j+1}}\cdots Y_{b_n},
 \qquad 0\le j\le n.
$$
Concatenation gives an orthonormal basis on nonuniform
patterns. A change XY to XX shifts the mobile boundary
right only when there is still a free Y there. If an X
follows it would come from an already forbidden XYX.
If the next Y belongs to a wall it would leave XYX.
The reverse can act on XX only if a Y follows the pair,
since otherwise it creates XYX. A left shift and its
reverse have the reflected group argument. In particular
all changes avoid the entangled pairs. The uniform X and
uniform Y sectors have zero compression of (1).

For a right shift from $H_s Y_d$ to $X_b H_q$, the XX
output of (1) contributes just when $b=1-s$, with
$q=1-d$ enforced by the next XY. The YY input instead
has $b=s$. Evaluating both gives
$$
\begin{array}{cc|r}
(s,d)&(b,q)&\mathrm{amplitude}\\\hline
 (0,d)&(d,0)&-w(-1)^d\\
 (1,d)&(d,1)&-w\\
 (0,d)&(1-d,1)&g\\
 (1,d)&(1-d,0)&-g(-1)^d
\end{array}
$$
and all left shifts are their adjoints. Thus the matrix
is the sum of independent path operators, with a scalar
$\mu$ for each cell.

## Choosing any length with $g=0$

Set $w=1$. For species zero multiply the basis at position
$j$ by $(-1)^{b_1+\cdots+b_j}$. Both species now have
ordinary hopping $-1$ on $j=0,\ldots,n$. Let
$$
 f(x)=2\cos(\pi/(x+2)),\qquad
 \Delta_n=f(n)-f(n-1)\quad(n\ge1).
$$
The sine basis gives the minimum $\mu-f(n)$ and a simple
orbital for each choice of species and bits. For target
$n\ge1$ choose
$$
 r=\tfrac12(\Delta_n+\Delta_{n+1}),\quad
 \sigma=\tfrac12(\Delta_n-\Delta_{n+1}),\quad
 \mu=f(n)-(n+4)r .
$$
Both $r,\sigma$ are positive. Indeed $f$ increases and
$$
 -f''(x)=\frac{4\pi\sin(\pi/(x+2))}{(x+2)^3}
          +\frac{2\pi^2\cos(\pi/(x+2))}{(x+2)^4}>0
 \quad (x\ge0).
$$
Summing the ordered increments gives, for all integers
$k\ge0$,
$$
             \mu-f(k)+(k+4)r\ge \sigma |k-n|.
$$
The bound applies independently to every interval.
On $L=(n+4)J$ sites the compressed minimum is $-rL$ and
the ground dimension is $(n+4)2^{(n+1)J}$. The uniform
sectors have energy zero. A gap is given by the minimum of
$\sigma,rL, f(n)-2\cos(2\pi/(n+2))$.
The entire price window is obtained by varying $r$
strictly between $\Delta_{n+1}$ and $\Delta_n$. Its width
is $2(n+4)\sigma=\Theta(n^{-3})$, while the midpoint
slack $\sigma=\Theta(n^{-4})$ by the derivative formula.
These comparisons include every sector of the leading
operator. At finite $U$ they give a fixed-ring packet
limit. They do not give exact ground degeneracies at
finite $U$.

## Verification

Codex GPT-6, 2026-12-19. No independent review. Run
`python3 domain.py` here with standard Python 3, about
two seconds. The [script](domain.py) expands the Bell
pairs, acts by (1) at $w=3,g=2$ and recompresses with
integer arithmetic. It compares every column with the
path table on one representative of every low orbit
through length 13, including patterns with several walls
and uniform patterns. [Counts](domain.txt).

The [full spectrum](SPECTRUM.md) extends spacing to
equal read and ordinary strengths and to explicit unequal
windows. The lowest orbital keeps exactly $2^n$ states
for every positive read on an $n$-bit tape, $n\ge1$.

A [one-site wall shift](SHIFT.md) can transfer an arbitrary
bit matrix. Its second-order return contains no two-cell term.

Another [wall choice](CONTACT.md) keeps two spin states
at both kinds of boundary and generates a species turn
only when a reader touches a wall.

Unequal high charges on the [two-state walls](ISING.md)
produce a ferromagnetic exchange through each tape and
a tunable leading Ising band of charge $1/2$.

The [endpoint criterion](ENDPOINTS.md) determines when
even time-dependent species-zero costs at both ends
leave a full $2^n$-dimensional tensor factor untouched.

The [terminal rotations](SWEEP.md) generate every
Majorana pair at equal strengths and nonzero species
splitting. The common untouched factor then has
dimension $2^{\lceil n/2\rceil}$.

An [additional Pauli product](SPECTATOR.md) gaps the
spectator Majoranas at first order on even tapes,
leaving $2^{n/2}$ states and a polynomial gap bound.

A [direct-step bound](NEUTRAL.md) rules out adding a
neutral third reader on the same two boundary sites
while retaining the two-state table on one bond step.

## Coupling both paths at once

A [different virtual swap](JUNCTION.md) acts at YX,
with unequal energies and mixing on the forbidden
XY states. Its return couples both terminal species
at once, with a positive determinant for the joint
coefficient matrix, while leaving ordinary bits
untouched. It uses the same four letters and interaction
range. This is a separate choice of high and low terms.

With nonzero mass and unequal hops the [first data
splitting](PAYLOAD.md) of that junction gives an
invertible $n$ by $n$ quadratic Majorana transfer at
every even $n$. A separate commutator controls the
gapless count. The test parameters yield gapped examples
on the designated paths.

An [asymmetric walk](ASYMMETRIC.md) keeps the simultaneous
return and now gives a certified gapless example at $n=2$,
with leading free $c_L=c_R=1$. A finite member does
not imply an unbounded family.

For the [original reflected walk](MIRROR.md) the leading
transfer is generically gapped at all even lengths.
A [signed wall](MIRROR_SIGNED.md) gives $n/2$ disjoint open
weight intervals of charge one for each fixed even $n$ at
large species separation and weak read. This classification
holds [uniformly over positive wall gaps](ALL_GAPS.md),
including the [fast wall limit](FAST_WALL.md).

The positive second wall channel admits
[exceptional charge-one masses](SOFT.md).
Adding [one exterior link](ONE_LINK.md) to a gapped
positive reflected member gives at most charge two.
This bound is [sharp for every even length from four](TWO_SOFT.md).
A [four-bit example](../d4_crossings_20261219/MIRROR_FOUR.md)
uses a single source column and a tuned phase.
