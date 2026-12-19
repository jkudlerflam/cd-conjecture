# Open-cluster prescription for the sixth-order tuning

**[Proved reduction, numerical evaluation.]** At the
[fifth tuning](FIFTH_BOUNDS.md) with $p=1/64$ the
[sixth tuning](SIXTH.md) is numerically
$g_6^*\simeq-6.677095\cdot10^7$. The Wick contractions
matter. They shift the estimate by about $-20734$ from
the value calculated with just the explicit bilinears.
The following prescription defines the coefficient
without rounding.

## Positive overlap through degree six

Continue [(11)](QUADRATIC.md#fifth-matrix-in-the-original-coordinates)
with the same notation on $r$ open gaps, using $Z=R Q$.
Write $Q_3=g_3 Y_* P_0-G X-U Z$. Then
$$
\begin{aligned}
 M_{6,r}={}&g_6 T-g_5 S
    +g_4(X^\dagger Y_*X-\operatorname{sym}(P_0^\dagger Y_* Z))\\
    &+g_3\operatorname{sym}(X^\dagger Y_* Z)+Z^\dagger G Z
                 -Q_3^\dagger R Q_3\\
    &-\tfrac12\operatorname{sym}(X^\dagger X M_{4,r})
     -\tfrac12\operatorname{sym}
       ((X^\dagger Z+Z^\dagger X) M_{3,r}) .
\end{aligned}                                                   \tag{15}
$$
Here $M_3,M_4$ have the earlier scalar subtraction only
through degree two. Indeed the graph through degree
three is $P_0-t X-t^2 Z-t^3 R Q_3$. The low action
starts at degree three, so the term in the high
equation from the graph times the low action begins
at degree four. Including the third column completes
the negative square in (15). The unknown fourth
column changes the quadratic form only at order seven
or higher. The metric at degrees two and three gives
the last two terms by the positive inverse square root.

In the [local rotation coordinates](../d3_flat_wall_20261219/LOCAL.md#a-bounded-rotation-at-each-degree)
the low overlap through degree two is also Hermitian.
Both generators at these first two degrees have zero
perfect compression separately and half the square
of the first generator is Hermitian. At fixed ring
size the isometry into the low band given by the inverse
rotation can be projected and normalized there at the
order of its block error. Its coordinate unitary relative
to the canonical one therefore starts at degree three.
Conjugating the periodic scalar coefficients through
degree three and the first nonscalar fourth coefficient
leaves (15) unchanged after summation to degree six.
## Only the pure hop calculation needs four gaps

Let $F_r$ sum the coefficients of (15) over all
placements of each even Majorana word, with the first
cell translated to zero, and put $F_r^h$ for the
same calculation with only wall hops in the perturbation.
The desired periodic coefficients are
$$
        F_3-F_2+F_4^h-2 F_3^h+F_2^h .                          \tag{16}
$$
Indeed a connected cluster of four cells needs all
three hopping walls, each at least twice for return.
Only pure hops contribute, and all other connected
clusters are already counted by the first difference
on three cells. The second difference isolates the
four-cell contribution. This follows from the same
canonical product and additivity argument as at
[degree four](REDUCTION.md#exact-finite-prescription).
Three-step displacements suffice in the middle of
the sixth return, so all needed gaps have one through
seven spins.

For pure hops each returning path exposes at most
three inactive positions, by counting outward steps
as in [the rank argument](QUADRATIC.md#counting-the-hops).
In particular the entire pure sixth coefficient is
quadratic up to a scalar. Its $X^\dagger X$ factor
is scalar since each two-hop return exposes just one
inactive coordinate. No such assertion is made about
the whole sixth order. On three cells a connected
term using both walls can have at most four inactive
positions. It has four hops and at most two spin
insertions of degree one or one of degree two, or
six hops. One spin insertion of degree two can use
two inactive coordinates. Thus only quartics and
bilinears besides scalars are needed. Terms on fewer
cells automatically have this property.

## Contractions and checks

Use sorted words $i^m \gamma_{j_1}\cdots\gamma_{j_{2m}}$
and $C_{ab}=\langle i\gamma_a\gamma_b\rangle$ for $a<b$,
extended by skew symmetry. In the sum of translated
words retain any two slots $a<b$ (numbered from zero)
and multiply the coefficient by $(-1)^{a+b-1}$ times
the Pfaffian of $C$ on the deleted slots. This is the
Wick quadratic part, by moving the retained two factors
to the front. Apply the [alternating mass functional](QUADRATIC.md#fifth-matrix-in-the-original-coordinates)
to the resulting bilinears and negate for $g_6^*$.

The contractions are the Fourier coefficients of
$i\,\mathrm{sign}(h)$ with phase $e^{-i k d}$ at
cell displacement $d$. This follows by using twice
the positive spectral projection for the Majorana
two-point function and omitting the identity on
distinct coordinates. In (2) the positive half-circle
splits at the interior root, with a definite symbol
on the first part. On the other part subtract half
the trace and divide the traceless matrix by its
positive eigenvalue. Conjugation supplies the other
half-circle. The script also checks the spin energy
from these contractions against the eigenvalue integral.

Run `python3 sixth.py` with [these dependencies](requirements.txt),
about ten seconds. See the [full spin calculation](sixth.py),
[shared matrix routines](fifth.py) and [output](sixth.txt).
It tests the pure return against (15) on two and three
gaps before using the more economical pure formula
on four. Residuals of the word reconstruction and
pure nonquadratic coefficients are checked to 0.05
and 0.01 in absolute coefficient units respectively.
These are floating tests with large cancellations.

Codex GPT-6, 2026-12-19. No independent review.
The [pure four-gap enclosure](SIXTH_BOUNDS.md) uses two states.
