# A full-rank quadratic coupling of the four-state payloads

**[Proved, first data splitting on a fixed ring.]**
For every even $n\ge2$ the [nearest-neighbor bond
(14)](JUNCTION.md) on four physical letters can select
$n$ bits per $n+4$ sites and couple the resulting data
by a **full-rank $n$ by $n$ Majorana transfer**.
The other $n$ Majoranas per cell have a gapped internal
path. Selection and the leading splitting include every
sector of the physical finite ring. The transfer is an
orthogonal involution times a positive matrix. Its rank
does **not** count massless modes. Below we give the
additional test needed for crossings.

Take $L=(n+4)J,\ J\ge3$, and $e>0$. Use $g>0$, $g\ne1$
and $m\ne0$. For selection it suffices to take the
[ordinary or equal-hop window (4)](SPECTRUM.md#explicit-open-windows)
with $|m|$ added to its left side. Both allow the required
strict inequalities. Take the high limit first, then
$\lambda\downarrow0$ at fixed length. At order one the
other allowed wall state costs one. The unperturbed
selection proof applies because the species mass changes
one tape energy by at most $|m|$. The selected ground
space has dimension $(n+4)2^{nJ}$ and all walls are
$\Omega$. We work in one translate. The return in (15)
does not move the walls or change the chosen wall state.

## Two extra Clifford generators

Write $P_b=Z_1\cdots Z_n$ for bit parity in one cell,
$\alpha_i=Z_{<i}X_i,\ \beta_i=Z_{<i}Y_i$. Work in the
[prefix gauge](SPECTRUM.md), with path $K$ on positions
$0,\ldots,n$, mass $mZ_c$ and hopping
$-I+g\Gamma_i$, where $\Gamma_i=X_c\alpha_i$.
The two types of terminal turns in (15) become
$$
             L_*=Y_c \quad (0),\qquad R_*=X_c P_b\quad(n).
$$
Indeed the right terminal gauge multiplies species zero
by $P_b$, while the left one is identity.
Crucially $L_*,R_*,Z_c,\Gamma_1,\ldots,\Gamma_n$
are pairwise anticommuting Hermitian involutions.

It follows that adding arbitrary small real combinations
of the terminal position projector and its indicated turn
at each end does not split the $2^n$ ground states.
The Schur induction of [the spectral proof](SPECTRUM.md)
still uses only a scalar and a Clifford vector at each
step. A fresh hopping generator anticommutes with all
earlier vector directions. Adding a scalar or a vector
at the next position preserves this form. Determinants
are still $2^n$-th powers, including with both turns.
The isolated ground multiplet hence keeps its multiplicity
by continuity. In particular the first and second order
operators for **any** such one-cell perturbation are scalar.

Write $E$ for the ground energy of $K$ and $P$ for its
ground projector. For $j=0,n$ put $A_0=|j\rangle\langle j|$,
$A_1=A_0 L_*$ or $A_0 R_*$ at the respective ends.
For every spectral projector $P'$ of $K$ the two diagonal
contractions $P A_i P' A_i P$ are scalar on $P$.
Indeed the terminal block of $P'$ is a scalar plus a
vector in $Z_c,\Gamma_1,\ldots,\Gamma_n$, by taking a
residue of the terminal resolvent from the opposite end.
Conjugating it by the turn negates the vector.
The terminal block of $P$ is a positive multiple of
a sign projection $p=(I+\gamma(u))/2$ for a real unit
vector $u$, writing $\gamma=(Z_c,\Gamma_1,\ldots,\Gamma_n)$
and using $\gamma(v)$ for a linear combination.
Compression of $\gamma(v)$ to $p$ gives $(u\cdot v)p$.
For the same reason $P A_1 P=0$. The off-diagonal
contractions with $01$ and $10$ are negatives of one
another. Their scalar part before compression multiplies
a single turn and vanishes there. The vector part
anticommutes with the turn.

## A common real coordinate system

Identify the ground space with the physical data by
projection onto the left endpoint and species zero,
normalized as in [the spectral proof](SPECTRUM.md#ground-multiplicity-and-physical-endpoint-maps).
For a turn $Y_c$ used at **either** end define
$$
 C_j(s)= P |j\rangle\langle j| e^{-s(K-E)}(I-P)
                           |j\rangle\langle j|Y_c P.
$$
We show that $C_j(s)=i\alpha(f_j(s))$ in these same
coordinates, where $\alpha(v)=\sum_i v_i\alpha_i$
and $f_j(s)\in\mathbb R^n$.

Here are details to control the basis at the far end.
Write $W$ for inclusion of the data in species zero.
At the left end the ground amplitude is a positive
multiple of $U_0 W$, where $U_0$ is a real Clifford
rotation taking the first unit vector to $u$.
In fact $p W$ has this form by applying the argument
below to $(I+\gamma(u))W/2$ and normalizing.
The boundary vector is not parallel to the first axis,
by the nonzero last edge in the terminal recurrence.

Whenever a map into a positive sign space of
$\gamma(u)$ is multiplied by a real scalar plus vector
$a+\gamma(v)$, its action there equals
$$
        a+u\cdot v+\gamma(v_\perp)\gamma(u),\qquad
        v_\perp=v-(u\cdot v)u .
$$
Unless zero, this is a positive multiple of a rotation
$\exp(\theta\gamma(q)\gamma(u))$ with $q$ a unit vector
orthogonal to $u$, or just a scalar sign. Indeed the
bivector squares to minus one. Conjugation rotates
the indicated plane and fixes its orthogonal complement,
by direct Clifford multiplication. Propagate a ground
vector from the left using the successive right subpath
inverses at $E$ multiplied by the preceding hopping.
These terminal inverse blocks and hoppings all have
scalar-plus-vector form, and are invertible by strict
subpath lowering and $g\ne1$. Thus the far amplitude is
a positive multiple of $U_n W$ for a product of the
same rotations. All rotations commute with $Y_c,R_*$
and $Z_c P_b$.

Now conjugate the terminal heat block back by $U_j$.
It is a scalar plus a vector, the latter rotated in the
real $(n+1)$-space. Between $W^\dagger,W$ the scalar
and first axis times $Y_c$ vanish, while
$W^\dagger\Gamma_i Y_c W=i\alpha_i$. This proves the
claimed formula. In particular the actual turn $R_*$ at
the right end produces $\alpha(f_n(s))P_b$, since
$R_*=Y_c(-i Z_c P_b)$, and $Z_c P_b$ commutes with
$K$ and reduces to $P_b$ on the ground data.

## Independence and reflection

Each list $f_j$ spans $\mathbb R^n$ as $s$ varies.
Indeed the terminal resolvent vector numerators of
[recurrence (2)](SPECTRUM.md#a-linear-degree-recurrence)
at the last position are
$$
 b_{n+1}=mD_n+(1-g^2)b_n,\qquad
 v_i=-2g(1-g^2)^{n-i}a_i,\quad 1\le i\le n .
$$
They have distinct degrees $2n,1,3,\ldots,2n-1$ with
nonzero leading coefficients. The same holds in reverse.
Consequently the vector residues span all $n+1$ axes,
since a functional killing all residues kills the
proper rational vector. Orthogonal rotation and deletion
of the first axis leave span $n$. The ground residue
vanishes after this projection, and the other exponentials
at distinct positive gaps are independent. In particular
$$
             G=\int_0^\infty f_0(s) f_0(s)^t\,ds>0 .             \tag{16}
$$

Reflect positions and reverse the order of the generators
$\alpha_i$ by a unitary on the data. Such a unitary exists
because a reflection of the $\alpha$ vector space normal to
$q$ is implemented by conjugating by $P_b\alpha(q)$,
and the reversal permutation is a product of reflections.
The combined operation preserves $K$ and $Y_c$, and
interchanges $C_0,C_n$. By the spanning property it hence
maps the real span of $i\alpha_i$ on the ground data to
itself. Anticommutators imply orthogonality, and applying
it twice fixes the whole span. Thus
$$
               f_n=O f_0,\qquad O^t=O,\quad O^2=I .
$$

## The first nonconstant coefficient

The first-order return is scalar by $P A_1 P=0$ and
the scalar terminal probability. At second order in
$\lambda$ classify the intermediate states by the
nonempty set of excited cells. With just one excited
cell, all others see their ground compression.
The contribution is exactly the second-order operator
of the sum of the resulting one-cell fields, hence
scalar by the two-extra-generator argument. With two
excited cells both vertices must use the same junction
because $J\ge3$. Use the integral of the product of the
two decaying heat blocks for the inverse energy sum.

At one end the $2$ by $2$ matrix of heat contractions
in the $A_0,A_1$ indices has scalar diagonal and
antisymmetric off-diagonal entries as proved above.
Terms with just one antisymmetric factor vanish in the
contraction with two copies of the real coefficient
matrix $D$ from [the joint response](JUNCTION.md#joint-response).
The two antisymmetric parts give twice its determinant,
by expanding the four surviving terms. Including the
minus sign of second order gives, up to a scalar, the
following coefficient on all cells $a$,
$$
 \begin{split}
  &-2\det D\sum_{a,i,j} B_{ij}
       (\alpha_i P_b)_a\otimes(i\alpha_j)_{a+1}
   + e\sum_{a,i<n}(1-p_i)(i\beta_i\beta_{i+1})_a,\\
  &\hspace{25mm} B=O G,\qquad
       p_i=P|i\rangle\langle i|P\ \text{as a scalar}.             \tag{17}
 \end{split}
$$
The last term follows from the [spectator proof](SPECTATOR.md).
Although the allowed YX space changed, both one-site
compressed Pauli matrices vanish on the selected Bell
state $\Omega$, which suffices at order $\lambda^2$.
On the heads they still vanish under the XY projection.
On data bonds the prefix sign cancels. The commuting
operators $Z_c\beta_i$ become $\beta_i$ in the chosen
coordinates. The spectator gap in this coefficient is
at least $2e/[n(|m|+1)]$ for even $n$.
Across cells the usual parity strings to the left turn
(17) into a Majorana bilinear, with the closing twist
set by the total parity. Here $P_b$ flips both sets
of Majoranas. This proves the fixed-ring statement and
full rank by (16).

## Crossing criterion

Drop the nonzero common scale. With $z=e^{ik}$ the
Hermitian Bloch matrix is $i(zB-z^{-1}B^t)$ up to
orientation. Since
$$
              B^{-1} B^t=G^{-1}(O G O)
$$
is similar to a positive definite matrix, the only
possible real zeros occur at $k=0,\pi$. The common
kernel is $\ker[O,G]$. In the sign splitting of $O$
its dimension equals
$$
              d_*=n-2\operatorname{rank} G_{+-}.               \tag{18}
$$
Indeed the commutator has zero diagonal and off-diagonal
blocks $2G_{+-},-2G_{+-}^t$. The kernel splits by sign.
On it the first derivative, up to an overall sign, is
the restriction of $B+B^t$, whose two diagonal blocks
are $2G_{++},-2G_{--}$ and off-diagonal blocks zero.
All zero modes therefore cross linearly, with opposite
slopes at the other momentum. This gives $d_*$ real
modes of each sign. For $d_*>0$ the **leading free**
chiral Virasoro charges are $c_L=c_R=d_*/2$ by counting
massless Majoranas. For $d_*=0$ the leading band is
gapped.

At $0<g<1,\ m<0$ the two sign spaces each have dimension
$n/2$ for even $n$. Indeed the reflection on ground data
varies continuously down to $g=0$ in the normalized
left-species-zero identification. For $g=0$ the ground
vector is the usual sine orbital in that species,
and its reflection acts on the data generators by ordinary
index reversal. The trace of the orthogonal involution
is integral and constant. Thus in this regime even full
rank of (17) is compatible with a complete absence of
crossings. Producing unbounded nullity in (18), or
changing this restriction through another interaction,
remains open. We make no fixed-coupling CFT claim.

## Checks

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 payload.py` with NumPy here in a few seconds.
[Script](payload.py), [output](payload.txt). For $n=2$
on three cells with the lengths fixed, the full second
order from (15), before the separate spectator term,
matches (17) on all 64 states up to a scalar with maximum
entry error below $10^{-17}$ and signal above $10^{-9}$.
At $n=2,4,6$ we check the common-coordinate reduction and
involution using spectral projectors of the literal walk.
Both probe choices give numerically invertible $B-B^t$.
These are tests on the designated paths, without checking
spacing at the test parameters. Tiny eigenvalues in the
printed floating point matrices are not certificates.

For the original reflected channel, (18) now has
[zero nullity generically at all even lengths](MIRROR.md).
Exceptional points and modified transfers need separate tests.
