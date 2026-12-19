# When a virtual one-site group flip gives only a direct bond

**[Proved, fixed-ring high limit.]** Consider the physical
four-state [domain reader](../d4_domain_reader_20261219/README.md).
Use positive high costs $D_{XY},D_{YX}$ with supports
$$
   P=(I+Z\otimes Z)/2,\qquad Q=(I+S\otimes R)/2
$$
respectively, where $S,R$ are transverse Pauli matrices
in the two physical bit bases. Each cost is arbitrary
on its indicated support, with nonzero eigenvalues
between $m>0$ and $M$. This includes [the signed
walls](SIGNED.md) and their variants. The other sectors
have zero high cost. Call the full sum $D$, with
kernel projection $P_0$. A regular group pattern has
no singleton runs and each boundary in its allowed
space. This gives the entire kernel by anticommutation
of the adjacent tests on a singleton.

Use $UD+\sqrt U W+K$, with an arbitrary bounded
nearest-neighbour sum $K$, at fixed ring length before
$U\to\infty$. The Hermitian bond $W$ has the following
arbitrary columns and their adjoints,
$$
              XX\to {\rm ran}\,P,\ {\rm ran}\,Q,\qquad
              YY\to {\rm ran}\,P,\ {\rm ran}\,Q .
$$
Thus each emission changes one group and creates a
forbidden pair on that bond. The four maps are
independent complex two-by-four matrices. The
adjoints kill the high ground inputs. The following
test is enough to rule out clean endpoint decoration
by these moves.

* At fixed groups, require that the finite operator
  after the high limit have no action on free data
  in either uniform sector or in regular patterns
  with arbitrarily long runs. In the latter patterns
  it suffices to test two data bits just before and
  two just after the head, with all other indices fixed.
  No hypothesis on the walk between group patterns
  is needed.

Then the **entire** high correction is the restriction
of a Hermitian nearest-neighbour bond, also on short
runs and between different group patterns. After
absorbing it into $K$, the fixed-group operator has
only run-length counts and independent boundary
terms. In particular no extra price for a head
touching a wall can be obtained this way. The
[opposite-swap obstruction](OPPOSITE.md) concerns
a different class of sources.

## Interior of a run

Orient an X run toward its XY head. On an X triple
with sites $1,2,3$ change the center to Y. Let
$A:XX\to{\rm ran}\,P$ act on the left and
$B:XX\to{\rm ran}\,Q$ on the right, with spectator
identities understood. Put
$$
 G=D_{XY,12}+D_{YX,23},\qquad
      V=A_{12}+B_{23},\qquad T=G^{-1} V .
$$
The supports $P_{12},Q_{23}$ span the eight-dimensional
output in direct sum. Each has dimension four and
$G\ge m\sigma I$, $\sigma=1-1/\sqrt2$ by
anticommutation. Hence $D_{XY,12}T=A_{12}$ and
$D_{YX,23}T=B_{23}$ separately. In particular
$$
     V^\dagger G^{-1} V
       =(A^\dagger D_{XY}^+ A)_{12}
                  +(B^\dagger D_{YX}^+ B)_{23}.                 \tag{31}
$$
Here $+$ denotes the inverse on the support and
zero elsewhere. This is the positive form **before**
the overall negative return sign. It holds whenever
the neighboring exterior tests do not touch this
triple. A fixed-group return uses the same flipped
site since the high operator preserves groups.
Thus on uniform X the entire return is a bond.
Use the reflected argument on uniform Y.

Subtract these bulk bonds when analyzing the remaining
fixed-group action. The resulting bounded same-group
terms in $K$ must each be a scalar plus a gradient
$H\otimes I-I\otimes H$. Indeed the sum on a long
uniform ring is scalar by hypothesis. In the Pauli
expansion the two-site terms have distinct supports
and the one-site parts must sum to zero. On an open
run a gradient acts only on the first and last
sites, neither a free data site. This explains why
a leftover operator on the two tested bits cannot
be removed by an ordinary counterterm.
## The last two bits

Now site 3 is the X of the allowed head on $3,4$.
Take all runs of length at least seven, so that the
two bits on $1,2$ are away from any other test. The
only changed denominator relevant to these data is
at the central flip of site 2. Flipping site 3 itself
uses only $A$ with the isolated cost $D_{XY}$, exactly
its bulk summand. Flips farther left see (31) or the
other end of the run. Flips on the Y side may see
the head but cannot see either free X bit.

Let $J$ include the support of $D_{XY,34}$, acting
identically on $1,2$, and $H$ be that cost on its
support. Adding this test to $G$ decreases the
positive inverse form by
$$
    T^\dagger J(H^{-1}+J^\dagger G^{-1}J)^{-1}J^\dagger T .      \tag{32}
$$
Indeed this is the inverse update identity, with
identity on site 4 understood in $G,T$. Thus (32)
is the residual **in the Hamiltonian**. Fix the head
input and output to $|c,1-c\rangle$ for $c=0,1$.
Since $T$ leaves site 4 fixed, $J^\dagger T$ on this
input sees only
$$
                   Z_c=\langle1-c|_3 T |c\rangle_3
$$
on $1,2$. But $P_{12} T=(D_{XY}^+ A)_{12}$ preserves
site 3, so $P Z_c=0$. The rank of (32) on these two
data bits is at most two. Being a scalar on four
dimensions forces it to vanish. More quantitatively,
its operator-norm distance to the scalars is at least
$$
             \frac{m\sigma}{2(1+\sigma)}\|Z_c\|^2 ,
$$
by the upper bound on $H^{-1}+J^\dagger G^{-1}J$
and the zero eigenvalue. This calculation works
even if the remote wall is fixed to just one allowed
state.

## Reconstructing the site map

Write $\delta=\max_c\|Z_c\|$. For the other high test
$Q_{23}T=(D_{YX}^+ B)_{23}$. With site 3 fixed to
$c$ the diagonal block of $Q$ is $I/2$ because $R$
is transverse. Twice its off-diagonal block is
unitary. Consequently
$$
 \|\langle c|_3 T |c\rangle_3-I\otimes L_c\|\le\delta,\qquad
        L_c=2\langle c|_3D_{YX}^+B|c\rangle_3 .
$$
Both diagonal blocks have the same $P$ component,
so $\|P(I\otimes(L_0-L_1))\|\le2\delta$. This norm
is the larger of the two row norms of $L_0-L_1$.
Putting $L_X=(L_0+L_1)/2$ gives
$$
    \|T-I\otimes L_X\otimes I\|\le(2+\sqrt2)\delta .
$$
In particular $A,B$ are within $M(2+\sqrt2)\delta$
of $D_{XY}(I\otimes L_X),D_{YX}(L_X\otimes I)$
respectively. Under the no-data hypothesis both
equalities are exact. Orient a Y run toward its
head in reverse spatial order and repeat, exchanging
the factors of both tests. This gives a site map
$L_Y:Y\to X$ in the same way.

## All matrix elements

Let $L$ denote the sum over sites of the block
off-diagonal map $L_X+L_Y$. No adjoint relation
between these two maps is required. On every high
ground input,
$$
                       W P_0=D L P_0.
$$
Indeed after a site changes its group, each incident
mixed-group boundary disappears and each incident
same-group bond acquires the corresponding cost.
All other tests still kill the input. This also covers
a run of length two. Hence the high inverse correction is
$$
  -P_0 W D^+ W P_0
     =-P_0 L^\dagger D L P_0
     =-P_0\sum_{i}
       (L_i+L_{i+1})^\dagger D_{i,i+1}(L_i+L_{i+1})P_0 ,
$$
using $L_i$ for the site summand in the last expression.
The first expression is the finite coefficient by
ordinary fixed-size Schur elimination since $P_0 W P_0=0$.
This proves the promised reduction. After adding
the resulting bond to $K$, the uniform-sector
gradient argument applies to the total. On regular
patterns mixed-group bonds are disjoint boundaries,
so the remaining action at fixed groups cannot
distinguish contact from separation beyond the
linear group and boundary counts.

The source class is specified bond by bond. A more
general perturbation could have amplitudes in allowed
pairs that cancel only after summing over bonds.
For four specific high costs a separate
[quartic certificate](CANCEL.md) covers those
interfering moves as well.

## Checks

Run `python3 flips.py` with NumPy here, under a second.
The [test](flips.py) checks (31), the rank and norm
bounds and reconstruction for 200 independent
random pairs of maps and 200 exact site-map cases.
It uses arbitrary positive cost matrices on the
supports and random transverse axes, seed 743150.

Codex GPT-6, 2026-12-19. No independent review.
