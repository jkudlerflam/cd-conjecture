# Conditioning of the fifth reciprocal crossing at mass two

November 29, 2026. **[Proved for the five-flavour leading coefficient,
independently agent-checked.]** A physical readout on `W R1` moves the
unconstrained fifth cosine while four prescribed cosine roots are held
fixed. The response changes sign across real branches. At the reciprocal
centre of the new ten-root point it is approximately `−364865.83157`
per unit readout. Compensated readout changes of `±10⁻⁶` retain ten
roots, while changes of `±3×10⁻⁶` give eight at the four tested
endpoints. A separate simultaneous rounding test gives an explicit
12-decimal chiral ten-root point. The corresponding 11-decimal reciprocal
rounding has zero Fermi points. These results quantify the physical
tuning of a finite `n=5` model.

## Physical coordinates and local responses

Use the original seven physical states and an unbiased W clock, mass 2,
unit walk, real matched opposite ports and only the right conversion.
The order-`λ²g²w₀²` carrier hopping `T` is fixed. For the reciprocal
test, both swap coefficients are real. Number orbitals from 0 to 4 and
let `w_j=2 sin²[π(j+1)/7]/7` for `j=0,…,5`. In physical weak units,

```
q = (μ,η,Re κL,Re κR,ζ)
M_ii = μ + η sum_(j>i) w_j + ζ w_i
M_(i,i+1) = Re κL sum_(j≥i+2) w_j + Re κR sum_(j≤i) w_j.
```

The new diagonal is a single physical projector. A vacuum head at
position `i` immediately precedes orbital `i`. Thus the projection of
the sum of `|W R1><W R1|` is `Σ_i w_i f_i†f_i` on all 32 occupations.
The [independent literal-clock calculation](../audit/calibration.json)
also checks this identity. No free diagonal entries or blocked physical
dimensions enter.

Write `x=cos k` and `P(x)=det(M+e^(ik)T+e^(−ik)Tᵀ)`. For real
controls this is a real polynomial of degree five, with nonzero leading
coefficient. Fix four roots at `k_j=(2j+1)π/8`, `j=0,…,3`. They are
the four zeros of `T₄(x)=8x⁴−8x²+1`. The top two Laurent coefficients
of the determinant at `z=e^(ik)` are `det T` and
`det T tr(T⁻¹M)`. Consequently

```
P(x) = 4 det T (x−x5) T₄(x),       x5 = −tr(T⁻¹M)/2.
```

The free cosine can be far from the physical interval. Denote the five
physical generators `∂M/∂q_a` by `B_a`. For
`h_j=M+e^(ik_j)T+e^(−ik_j)Tᵀ`, the four constraint rows and trace
row are

```
G_ja = tr(adj(h_j) B_a),     l_a = −tr(T⁻¹B_a)/2.
```

At an exact root the chemical-potential derivative
`G_jμ=tr adj(h_j)` is the product of the four nonzero physical
eigenvalues, so `G_ja/G_jμ` is the Hellmann–Feynman expectation of
`B_a` in the crossing eigenvector. Let `G_old` be the four columns
other than the readout. On a four-node solution with invertible
`G_old`, the physical tangent and fifth-root derivative are

```
d q_old/dζ = −G_old⁻¹ G_ζ,
d x5/dζ = l_ζ + l_old · (d q_old/dζ).
```

Here `l_ζ=+232332.25836960…`. It is the derivative when the other four
coefficients are held fixed. The actual four-node response includes
their refit. The first three rows below are in the order of Team A's
[real mass-two anchors](../../../d7_larger_n_20261129/continuation/anchors5.json).
The last row is near the real part of the separately found [ten-root
input](../projective/input_n5_first.json), at its stated nonzero readout.

| Centre | Fifth cosine | Conditioned derivative `dx5/dζ` | Numerical condition of the four physical node rows and four original controls |
|---|---:|---:|---:|
| Anchor 1, ζ=0 | −80687.7092690 | +502993.73089 | 902930 |
| Anchor 2, ζ=0 | +50479.1712600 | −161296.15827 | 112263 |
| Anchor 3, ζ=0 | −86255.5926721 | −211479.91457 | 299732 |
| New real centre | within 10⁻¹⁵ of 0 | −364865.83157 | 74774 |

The first three sensitivities quantify a local extension of the prior
control family. Their linear extrapolations to `x5=0` require
finite changes in ζ and do not prove the four branches connect to the
new solution. The [rational output](fixed_nodes.json) includes all
four components of each tangent, the derivative intervals, and the
condition numbers after appending a unit-norm fifth trace row. The
nonzero derivative and invertible four old columns also imply an
invertible five-by-five Jacobian for the four constraints and trace.

## Compensated moves around the new centre

Keep mass 2, all imaginary swaps zero, and set the readout to the
stated value in the new input plus a displacement indicated below. At
each displacement refit the four real old controls to the same four
prescribed roots. The script proves existence and local uniqueness of
that refit in an explicit `10⁻²⁹` maximum-norm box. Beside the
implicit refit it supplies the four terminating 45-decimal centre
values and directly certifies the root count at those finite rational
parameters. The centres are held fixed as the microscopic ring grows.

| Readout displacement | Fifth cosine on the four-node refit | Simple real momenta |
|---:|---:|---:|
| −0.000003 | +1.09437152535189 | 8 |
| −0.000001 | +0.36484070250259 | 10 |
| 0 | within 10⁻¹⁵ of zero | 10 |
| +0.000001 | −0.36489098202810 | 10 |
| +0.000003 | −1.09482404179602 | 8 |

These are five pointwise counts under a coordinated change of five
real coefficients. They do not certify an independent-coordinate box.
All the real reciprocal points retain opposite-pair resonances. The
[independent check](../audit/conditioning_checks.json) re-evaluates the
trace on each solution box and counts all roots at the displayed finite
rational centres in the two Cayley charts.

## Decimal rounding at fixed mass

Take the real part of the new mass-two input. Simultaneously round all
five real physical coefficients to the nearest multiple of `10⁻ᵖ`,
with `Im κL=Im κR=0`. Retain the same exact carrier. The reciprocal
counts are **zero for each `p=7,…,11` and ten for each `p=12,…,17`**.
This threshold belongs to this specified rounding map. It does not
impose a necessary number of significant digits on every Hamiltonian.

In weak units, the literal 12-decimal point with a single imaginary
quadrature is

```
μ       =  0.024314899372
η       =  0.005987840689
κL      =  0.005712545889 + 0.000000000001 i
κR      = −0.000859556661
ζ       = −0.095144883110.
```

The independent cubic-clock certificate gives ten simple roots, minimum
root chord above `0.089324632588`, all 55 unordered pair products
separated by more than `0.001117451158`, and minimum absolute physical
slope above `2.8957821×10⁻¹³ λ²g²w₀²`. The weak projector and extremely
small imaginary exchange remain part of this model. These properties
concern its leading symbol in the selected sector. [Literal
input](input_n5_rounded12.json) · [Independent
certificate](../audit/certificate_rounded12.json)

The leading determinant harmonic at mass 2 is
`det T≈−7.8414107381×10⁻²¹`. For the original anchors its magnitude
divided by the spectator eigenvalue product at the four prescribed
nodes ranges from `4.3×10⁻¹⁶` to `1.3×10⁻¹⁵` in the physical leading
energy units. At the new real centre this ratio ranges from
`1.36×10⁻¹³` to `5.16×10⁻¹³`. This ratio is a determinant sensitivity
for the stated nodes; the signed slopes and the tuning of different
physical parameters require their own calculations.

## Validation

The transfer `T` is rebuilt by Team A's exact rational carrier formula.
For the neutral clock a rational enclosure of
`2 cos(2π/7)` gives all six algebraic weights. The four prescribed
sines and cosines use nested rational square-root enclosures. Let
`F(q)` be the four exact determinants. At a rational centre `q₀`, let
`A` be the inverse of the four-column Jacobian calculated from rational
midpoint inputs. Each clock or trigonometric entry error is bounded
explicitly. On every four-control box the modulus of a one-particle
Hamiltonian entry and the magnitude of a physical basis entry are both
at most one. If the entry errors are `e_H,e_B`, determinant and
single-derivative errors are bounded by the telescoping Leibniz estimates

```
|δ det h| ≤ 5!·5 e_H,
|δ G_ja| ≤ 5!·5(e_B+4e_H).
```

The calculation encloses `c=sup ||I−A DF||_∞<1` on the stated box and
verifies `||A F(q₀)||_∞ < 10⁻²⁹(1−c)`. Banach's fixed-point theorem
then encloses a unique exact four-node solution. For the tangent use
`t₀=−A G_ζ(mid)` and
`||t−t₀||_∞≤(||A||_∞ e_G+c||t₀||_∞)/(1−c)`. The trace row is
linear in the same physical profiles, so its error transfers to the
derivative. The contraction upper bound for all eight boxes is below
`4.55×10⁻¹³`.

For the separate finite-decimal checks, five disjoint rational cosine
brackets have opposite certified determinant signs at their endpoints.
For `|x|>1`, the real continuation uses
`x(T+Tᵀ)+√(x²−1)(T−Tᵀ)`; reversing the square-root sign transposes
the matrix. The degree-five count exhausts every root.

For the rounding test, six rational unit phases give six determinant
enclosures. Rational interpolation produces the degree-five Bernstein
coefficients on `[−1,1]` with rigorous error intervals. After dyadic
subdivision each leaf has zero or one strict sign variation, hence
exactly that many interior roots by Descartes' rule and parity. All
subdivision endpoints exclude zero. This proof distinguishes a missed
crossing from a genuinely empty Fermi level.

From the repository root, with NumPy available for the displayed
condition numbers, run

```sh
python3 contrib/d7_clock_variants_20261129/n5/conditioning/fixed_nodes.py
python3 contrib/d7_clock_variants_20261129/n5/conditioning/rounding.py
```

The runs take a few seconds in total and need no many-body diagonalization
or IAS job. The [fixed-node data](fixed_nodes.json) and [rounding
data](rounding.json) retain the literal input coordinates. Author and
independent auditor were GPT-6.2 Astra Max agents `/root/d7route` and
`/root/d7audit`. No microscopic central charge is inferred here.
