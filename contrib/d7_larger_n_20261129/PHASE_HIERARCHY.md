# Coefficient hierarchy at six flavours

The closing test fixes all four real weak coefficients, the carrier mass,
and the original seven-state clock, walks, port and conversion. The real
reference point has ten simple zeros. The adjustable quantities in this
test are the imaginary generator coefficients of the LL and RR exchanges.
[Exact reference](audit/input_n6_pilot.json)

## Two coordinated swap phases

The independent searchers computed the signed displacement of each root
under the two physical phase generators. If D is the determinant at a
simple root, the angular response to a generator y is −(∂D/∂y)/(∂D/∂k).
The same response follows from the physical matrix element divided by
the signed band velocity. A two-dimensional minimax fit to these
displacements gave direction (8.80615,−1) after setting the smaller
nonzero magnitude to one. Fitting the determinant responses at the
intervening extrema gave (8.77974,−1). An independent 105-digit physical
calculation recovered both directions. [Derivative check](continuation/phase_response_check.json)

A one-CPU IAS survey tested 28 directions and 421 distinct phase
pairs. It found two, four, six, eight and ten crossings in 46, 62, 23,
68 and 222 sampled cases, respectively. These are numerical counts.
Two independently certified ten-root choices illustrate the observed
tradeoff with pair and velocity margins.

| Phase coefficients (Im κL, Im κR) | Nonzero weak real-quadrature spread | Improvement over one phase | Lower root chord | Lower 55-product chord | Lower absolute physical slope in τ |
|---|---:|---:|---:|---:|---:|
| 0, +1e−14 | 7.57138e12 | reference | .30904872 | .00063478343 | 1.3166301e−16 |
| −8.35e−12, +9.52e−13 | 7.95314e10 | 95.2× | .19000985 | .0081789918 | 7.6479634e−17 |
| −9.83e−12, +1.12e−12 | 6.76016e10 | 112× | .07143108 | .00061063495 | 3.1491168e−17 |

The real background and mass are identical in all three rows. Each
has five left/right pairs in the lowest band and one residual complex
Cayley pair. With only Im κR at 3e−14, four real crossings remain. The
two-phase calculation changes the coefficients of two existing transition
supports. It uses a second independent real quadrature. The weak
matrix-unit magnitude ratios in the table all round to 18.2713.
The displayed improvements are measured relative to the specified
one-phase point. The optimum over all physical controls and masses remains open. [Balanced source](audit/input_n6_balanced.json) · [Physical certificate](audit/certificate_n6_balanced.json) · [Smallest observed spread](audit/certificate_n6_lowest_spread.json) · [Full IAS observations](data/uc29-a-phase6-1442/results/phase6.json)

## Necessary coefficient bound when two Bloch roots can leave the circle

**[Algebraic.]** Write
$Q(z)=\det(z^2 T+zM+T^{\mathsf T})=\sum_{j=0}^{12} A_j z^{12-j}$
with $A_0=\det T\ne0$. Suppose at least ten roots lie on the unit
circle, counted with multiplicity. Choose ten such roots. If the other
two lie off the circle, Hermiticity makes them $r e^{i\theta}$ and
$r^{-1}e^{i\theta}$. If all roots are on the circle, any remaining two
also have a product of modulus one. In either case their sum has modulus
at most $|A_1/A_0|+10$, by Vieta and the sum of the chosen ten. The
degree-j coefficient of the product of the ten-root factor and the
remaining quadratic therefore satisfies

    |A_j| ≤ [C(10,j)+10 C(10,j−1)+C(10,j−2)] |A_0|
            + C(10,j−1) |A_1|.

Out-of-range binomial coefficients vanish. The same argument applies
at degree 2n with 10 replaced by 2n−2. It permits up to two roots off the circle. It therefore applies to the certified n=6 examples
with ten physical roots and to proposed larger-cell partial counts.

## Rigorous single-phase limitation

Set exactly one exchange phase to a real y in normalized units. Fix all
other coefficients to the reference point. Real T and conjugation give
$A_j(-y)=\overline{A_j(y)}$. In the determinant expansion each M insertion
costs one degree of z from the leading term and T^T costs two. Hence
$\operatorname{Im} A_j(y)$ is an odd real polynomial of degree at most j.
For j≤6 it is $y(b_0+b_1y^2+b_2y^4)$. The first harmonic has the form
$A_1=c+i a y$ with real c and a. The constant $A_0$ is real.

The rational interval calculation obtains these responses from the actual
sqrt(2) clock and carrier. Writing P for the certified Cayley determinant,
the exact identity is

    Q(z) = (z+1)^12 P((z−1)/(i(z+1))) / 4^6.

The true coefficients at y=0,1,2,3 are enclosed by outward rational
arithmetic. Interpolation of $\operatorname{Im} A_j(y)/y$ at $y^2=1,4,9$ encloses the
three real polynomial coefficients. At j=2 only the linear term survives.
When $|b_0|>10|a|$, the coefficient bound forces the global ceiling

    |y| ≤ (146 |A_0|+10 |c|)/(|b_0|−10 |a|).

At subsequent j, an already established ceiling Y gives
$|\operatorname{Im} A_j(y)|\ge |y|(|b_0|-Y^2|b_1|-Y^4|b_2|)$.
Inserting this into the same coefficient bound successively tightens
the ceiling. Integer rational arithmetic rounds each new ceiling upward.

| Single nonzero phase | Necessary upper bound on its magnitude for at least ten unit roots | Necessary lower bound on nonzero weak quadrature spread |
|---|---:|---:|
| Im κR | 4.35030e−12 | 1.7404e10 |
| Im κL | 3.83375e−11 | 1.9749e9 |

The independent 105-digit direct Fourier computation gives the same
limits, with fifth-harmonic linear response magnitudes 2.56738e−9
for RR and 2.91331e−10 for LL. [Independent Fourier check](continuation/one_phase_check.json)

The spread bounds use the fixed physical R1 field magnitude
.0757138454526473. These global exclusions hold on the two coordinate
axes at the stated mass and fixed real controls. The y=0 centre has
exact opposite-pair resonances and its vanishing quadrature is omitted
from its coefficient spread. [Interval calculation](algebra/two_off_circle.py) · [Certified successive ceilings](algebra/two_off_circle.json)
