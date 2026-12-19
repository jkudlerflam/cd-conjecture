# The complete fifth coefficient is quadratic

**[Proved.]** For the [six-crossing bond](README.md),
including (8) of [the crossover calculation](FIFTH.md),
the full fifth coefficient on perfect cells is a scalar
plus a quadratic Majorana translation sum of range at
most two cells in the ordered convention of (2).
Consequently the first-order Wick symbol in the tuning
rule comes directly from bilinear traces. There is no
infinite-sea contraction to evaluate. This statement uses
the actual cancellation of the periodic third coefficient.

## Change of coordinates

Use the [ordered list of spins](REDUCTION.md) and take
the ring cut outside each connected cluster. A path
returning through degree five uses zero, two or four
wall moves. We may keep separate formal parameters
on moving walls. The canonical low-space isometry
of a finite cluster is the isometry with positive
overlap onto the static doublets, obtained by polar
normalization of the low spectral projection there.
It exists analytically near zero because the cluster
gap is positive. Disconnected problems have the product
isometry, since both their projection and positive
overlap factor. Hence the compressed Hamiltonian is
additive. As in [the subtraction proof](REDUCTION.md#exact-finite-prescription),
only clusters of at most three adjacent gaps can
contribute per cell. A spin term on a shifted cut
requires motion of the corresponding wall.

On each original four-spin group apply the **same**
spin-only orthogonal change in all layouts. It separates
the active and inactive subspaces of the unshifted
spin quadratic form for small $t$. Explicitly project
the initial planes onto the continued spectral clusters
of the square of the skew matrix and normalize their
columns by the positive inverse square root. This
gives a real analytic orthogonal matrix equal to the
identity at zero. Lift by exponentiating its near-zero
skew logarithm in the Majorana bilinears. Its derivative
mixes active and inactive coordinates only, so it has
zero compression at degree one. One may also identify
the continued active vacuum with the original one
by an active rotation and scalar phase of zero compressed
derivative. The gap separating that vacuum is fixed.

The wall moves still have identity spin action. On
unshifted gaps we now have an active Hamiltonian plus
an inactive scalar and an on-cell bilinear beginning at
$t^3$, since the [second-order spin cancellation](REDUCTION.md#first-two-degrees)
is exact. In the transformed problem use the canonical
isometry again. When pulled back it differs from the
original canonical low coordinates by a unitary
$I+O(t^2)$ since the first-order change has zero
compression. The same is true of the perfect-cell
rotations in [the physical proof](PHYSICAL.md), since
their first generator maps a perfect ring off the
perfect space. The periodic compressed coefficients
through degree three are scalars. Therefore these
coordinate changes do not affect the periodic matrix
through degree five. It suffices to prove quadraticity
in the separated coordinates after summing.

## A rank loss at the growing end

Consider a move to the right. The left group grows.
The change of its static cut and spin interactions,
before rotation, involves the following original
coordinates, with group subscripts on parentheses:
$$
     (x_4,y_4)_{\rm left},
                 \qquad (x_1,y_1,x_2,y_2)_{\rm right}.
$$
Indeed an end field is removed, another moves from
1 to 2, and the bond on positions 1,2 is replaced by
the one crossing the old cut. The uniform site field
does not change. A move to the left uses
$(x_1,y_1)$ on the growing right group and
$(x_3,y_3,x_4,y_4)$ on the shrinking left group.

The rows giving the first-order projection of the
old active coordinates onto the new inactive plane
are, up to sign, $B_j M^{-1}$ of the
[spin calculation](REDUCTION.md#first-two-degrees).
With zero-based coordinates along the active path the
rows $1,2,3$ of $M^{-1}$ have support in
$\{0\},\{3,5\},\{0,2\}$ respectively. In particular
the coefficients on **both $y_1$ and $y_4$ vanish**.
Thus at the growing end the projected endpoint $x$
is $O(t)$ while its $y$ is $O(t^2)$. All inactive
factors from that group in the cut difference lie in
the span of these two particular vectors. A nonzero
exterior pair therefore costs at least three powers
of $t$. At the shrinking end there is just one
originally inactive direction among the listed
coordinates. A nonzero exterior pair there costs at
least one power of $t$.

This applies to arbitrary products. To extract the
degree-four Clifford part on the two inactive planes,
anticommute off contractions. Every surviving term
needs four independent remaining vectors, two from
each group, with antisymmetrization in each pair.
It therefore costs $t^4$ or higher. An insertion of
the unshifted inactive splitting already costs $t^3$.
With the other factors at degree zero it sees just
one exposed inactive position and cannot supply a
quartic term.
## Counting the hops

The support argument also applies inside resolvents.
For example expand the spectral projection on a fixed
small contour around the static ground packet by the
resolvent series and form the positive-overlap isometry
by its convergent series. The unshifted resolvents use
active coordinates only before the third-order inactive
splitting. At a shifted wall the zeroth-order Hamiltonian
uses the active coordinates and at most the exposed
inactive direction. Its resolvent lies in the same
Clifford algebra by finite-dimensional inversion. More
explicitly one can treat the inactive factors of the
cut difference as formal vectors depending on $t$.
The algebra generated over analytic germs by these
vectors and all active Majoranas is closed under every
required resolvent, since the adjugate polynomial has
analytic coefficients and its determinant has a nonzero
constant term on the contour. Active vacuum projections
do not introduce new inactive coordinates. This justifies
the exterior-product power counting even when denominators
depend on the same vectors.

With two hops only one wall moves and there is a single
displacement of one step. At most three powers of the
spin perturbation remain. The rank argument excludes
a quartic. With four hops the entire returning path has
at most two outward steps, counting growth of the sum
of absolute wall displacements. Only these can first
reach a new inactive coordinate at a shrinking edge.
Repeated visits and inward steps introduce none. Thus
the union of all zeroth-order resolvents uses at most
two originally inactive positions. The one remaining
degree can introduce at most one more inactive factor.
Indeed each first-order spin term has at most one
inactive index in the original coordinates. The
first-order rotation in a quadratic form changes only
one coordinate at a time. This argument includes
products with intermediate returns to the ground
layout. With no hops the separated spin Hamiltonian
is already quadratic.

All operations are even. After the active vacuum
contraction the surviving Clifford degree is at most
two, and the connected support gives the asserted
range. This completes the proof.

## Fifth matrix in the original coordinates

Use $P_0,U,X,Q,G,T,S$ of [(4)](REDUCTION.md#exact-finite-prescription)
on $r=2,3$ open gaps and put $Z=R Q$ here. With
$\operatorname{sym}(C)=C+C^\dagger$, the canonical
fifth matrix is
$$
 \begin{aligned}
 M_{5,r}={}&g_5T-g_4 S+
    g_3\big(X^\dagger Y_* X-\operatorname{sym}(P_0^\dagger Y_* Z)\big)\\
      &+\operatorname{sym}(X^\dagger G Z)+Z^\dagger U Z
           -\tfrac12\operatorname{sym}(X^\dagger X M_{3,r}).
 \end{aligned}                                                   \tag{11}
$$
Indeed use the trial columns $P_0-tX-t^2 Z$ as in the
fourth-order calculation. After $E_0+t e_1+t^2 e_2$
subtraction their residual is $O(t^3)$, so replacing
their high components by the exact graph changes the
form only by $O(t^6)$. The exact graph has the same
first two high coefficients by the complementary
equation. Its metric begins with $I+t^2 X^\dagger X$.
Conjugating by the positive inverse square root gives
the last term of (11) since the remaining low matrix
starts at degree three. Individual open clusters can
have nonscalar $M_{3,r}$ even at the periodic tuning.

Take the sums of bilinear coefficients over placements
in $M_{5,3}$ minus those in $M_{5,2}$ by the connected
argument above. A coefficient of $iL_j R_{j+l}$ enters
$(m_5(\pi))_{12}/(2i)$ with sign $(-1)^l$, and one of
$iR_j L_{j+l}$ with the opposite sign. Same-species
terms vanish there. This gives $g_5^*$ by negation.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
Run `python3 fifth.py` with NumPy from this directory,
about one second. The [floating check](fifth.py) expands
the full matrices on the even Majorana words and tests the
higher coefficients at $p=1/64$. See [output](fifth.txt).
The tiny numerical residuals on those words are separate
from the analytic proof of quadraticity.
