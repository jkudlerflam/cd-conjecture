# Cancellation and the three-gap formula

Use [bond (1)](README.md) and identify nearby layouts by
the ordered list of spins. Choose the cut outside the
cluster under consideration. In these coordinates the wall
hop has identity spin matrix. Through degree four on a long
ring each returning path must restore every wall since there
are more than four walls and they cannot cross. In particular
the number of hops is even. The arguments apply also on
open clusters with the two outside walls fixed.

## First two degrees

The [active path](../d3_flat_wall_20261219/AXIAL.md#factorization)
in an unshifted gap has ordered coordinates
$$
             x_1,y_1,y_2,y_3,y_4,x_4 .
$$
Use a real skew matrix $M$ with upper diagonal
$(3/4,1,1,1,7/25)$, writing the Hamiltonian as
$-i\sum_{j<k} M_{jk}\gamma_j\gamma_k$. The two inactive
positions are $x_2,x_3$. The field and $XX$ perturbation
in this gap is
$$
        -i p\sum_j x_j y_j+i q\sum_{j=1}^3 x_{j+1}y_j .
$$
It compresses to a scalar since a single active Majorana
has zero vacuum expectation. Two hops expose at most one
inactive position and have scalar return by [the even algebra
argument](../d3_flat_wall_20261219/MOVING.md#why-the-leading-return-is-quadratic).

For the spin-only problem the coupling from the two inactive
positions into the active path has rows
$B_j=p e_{y_j}^t-q e_{y_{j-1}}^t$, $j=2,3$, times $t$.
Eliminating the active submatrix at zero gives second
skew coefficient $B M^{-1} B^t$ plus the direct term.
Indeed a first-order orthogonal rotation removing the mixed
block has this same Schur coefficient, since the original
inactive block and its linear part are zero. The rotation
lifts by Majorana bilinears, and the active vacuum energy
changes only by a scalar. Number the six coordinates from
zero. Rows $1,2,3$ of $M^{-1}$ have support, respectively,
in $\{0\},\{3,5\},\{0,2\}$, with entry $(2,3)=-1$.
Thus the upper entry of the Schur coefficient is $-p^2$.
The term $-p^2 t^2 Y_*$ cancels it because
$Y_j X_{j+1}=i x_j x_{j+1}$. The second coefficient is
therefore scalar on every cluster.

## No third-order link

Only two hops and one spin perturbation need checking.
Apply the same first-order rotation on the **original**
four-spin groups, even in the shifted configurations.
In particular this commutes with the identity spin hops.
At the original positions the order-one spin perturbation
after rotation has no inactive indices. At a shift, the
additional first-order terms are the change of $W_1$ with
the cut and the commutator of the generator with the
change of the active Hamiltonian. This rotation leaves
the first nonscalar effective matrix invariant, since
its low-space coordinate map tends to the identity and
all lower coefficients are scalar.

Consider a hop to the right, so the left gap grows by
one and the right one shrinks. Only $x_2$ of the right
gap is newly active. On the growing side only $y_4,x_4$
enter the change of the active Hamiltonian. The new $XX$
link uses $y_4$ and the crossed $x_1$, both originally active.
The generator rows coupling to the inactive positions
are proportional to $B_j M^{-1}$. By the supports above
only $x_2$ can enter from the growing side in the $p$
term, and only $x_3$ in the $q$ term. For a hop to the
left the shortened side exposes $x_3$. The growing side
now sees the change at $x_1,y_1$, so only $x_3$ can enter
there with $p$ and only $x_2$ with $q$.

Complex conjugation followed by $Z$ on the even sites of
the ordered spin list preserves the static problem, hops
and $p$ term, and negates the $q$ term. On $i x_j x_k$
it gives the sign $-(-1)^{j+k}$. Thus the equal-parity
pair required by $p$ is forbidden, and the opposite-parity
pair required by $q$ is forbidden as well. This test applies
to the compressed matrix in the original basis, also after
the near-identity change above. All remaining degree-three
terms are scalars or on-cell bilinears by parity.
Since $Y_*$ contributes one unit per $iL_jR_j$, there is
a unique $g_3$ cancelling this last coefficient on a ring.

## Fourth degree and support

Use the original coordinates again. A spin-only cluster
acts within a gap. A four-hop term has the structure of
[the moving-wall proof](../d3_flat_wall_20261219/MOVING.md#which-connected-intervals-are-needed).
In particular only $R_jL_{j+2}$ can reach distance two.
Two hops with two single insertions of $W_1$, or one
insertion of $Y_*$, use at most three inactive indices,
since a hop excursion exposes at most one and each $W_1$
contains at most one. This remains true of all reduced
resolvents by finite-dimensional functional calculus.
The initial active vacuum removes odd products. Therefore
all connected results are quadratic up to scalars.
On adjacent gaps **all four** pairings are now allowed.
An intercell term uses at least two hops and hence at most
two $W_1$ insertions. The same conjugation sign shows that
$B,H'$ are even polynomials in $q$ of degree at most two
and $D,F$ are linear in $q$. The $g_3,g_4$ terms have
no intercell effect at this order.

## Exact finite prescription

Take $r=1,2,3$ consecutive gaps with only the $r-1$
internal walls mobile. Keep the wall number and spin
order. At displacement $s=(s_1,\ldots,s_{r-1})$ the spin
lengths are $4+s_j-s_{j-1}$ with $s_0=s_r=0$. Let $P_0$
be an isometry into the original ground doublets, $E_0$
the static energy and $R$ the reduced inverse of
$H_0-E_0$, zero on their product space. It suffices to
include displacements reachable in two hops. Write
$$
\begin{aligned}
 e_1 I &=P_0^\dagger W_1 P_0,\quad U=V+W_1-e_1 I,\quad X=R U P_0,\\
 e_2 I &=P_0^\dagger(-p^2Y_* P_0-U X),\quad G=-p^2 Y_*-e_2 I,\\
 Q &=G P_0-U X,\quad
 T=P_0^\dagger Y_*P_0,\quad S=P_0^\dagger Y_* X+X^\dagger Y_*P_0,\\
 M_{3,r}&=g_3 T+p^2 S+X^\dagger U X ,\\
 M_{4,r}&=g_4 T-g_3 S+X^\dagger G X-Q^\dagger R Q .
\end{aligned}                                                     \tag{4}
$$
These are the Schur coefficients after subtracting
$E_0+t e_1+t^2 e_2$. For example insert
$P_0-t X-t^2 R Q$ in the shifted quadratic form.
The complementary equation holds up to $O(t^3)$ so the
error from this substitution is $O(t^6)$ by completing
the square. A spectral shift starting at degree three
affects the complementary return only at degree five.

For a Pauli bilinear in (2), take the sum of its coefficients
over all placements in $M_{j,r}$, by normalized traces.
The infinite periodic coefficient per cell is that sum
for $r=3$ **minus** the one for $r=2$, at each of
$j=3,4$. To justify this, give each perturbation term
a separate formal variable grouped by original gap for
spin terms and by wall for hops. A spin on a newly
formed bond across an original cut uses the wall variable's
support on both adjacent gaps and requires displacement
of that wall. With a wall hop disabled the two sides
decouple. Equivalently, use one variable per hopping
wall only and keep all the spin terms. All first and
second coefficients stay scalar for arbitrary such
variables. On disconnected components the degree-three
and four Schur matrices add. Indeed the product of
the local low-space isometries with positive ground
overlap is an isometry onto the low packet of the sum
with positive ground overlap. Its compressed Hamiltonian
is additive. The ground overlap is $I+O(t^2)$, so the
Schur equation on these projected columns gives the same
two matrices through degree four, even with nonscalar
degree three. This argument uses fixed finite clusters.
Hence the coefficients grouped by the set of used walls
vanish on disconnected supports. Only one gap, two
consecutive gaps or three consecutive gaps remain. Their
multiplicities in an open cluster of size $r$ are
$r,r-1,\max(r-2,0)$, giving the subtraction rule.
The ring has one of each per cell. A cut outside each
cluster implements the same spin trace locally.

Set $g_3$ to the negative periodic on-cell coefficient of
$M_3$ evaluated at $g_3=0$. This definition and the
[other tuning equations](README.md#fourth-order-chain-and-tuning)
use these periodic differences. Finite-dimensional
perturbation theory at the original static gap now gives
the levels of (2) up to $O_L(t)$ in rescaled units,
in five copies with the translated spin seam.

Codex GPT-6, 2026-12-19. Analytic reduction. No independent review.
