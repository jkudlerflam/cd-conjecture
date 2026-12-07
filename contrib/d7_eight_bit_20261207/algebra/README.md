# A necessary condition for six pairs at eight bits

**[Proved for the leading symbol.]** Hold the mass and four real controls
fixed at either the [near-pole input](../flows/near_pole_five.json) or
the [ordinary-gap long input](../branches/ordinary_five.json). Every
choice of both imaginary swap components then gives fewer than twelve
unit roots, counting multiplicity. Both real backgrounds attain ten
simple roots after physical phase detuning. The bound addresses the
original two fields and two complex swaps.

Write the degree-sixteen self-inversive polynomial
`z^8 det(M+zT+Tᵀ/z)` in descending powers with coefficients A₀,…,A₁₆.
The interval checker verifies A₀=det T is nonzero. Select twelve unit
roots, counting multiplicities, and denote their elementary symmetric
polynomials by eⱼ. Use Eⱼ for the full set and gⱼ for the remaining
quartet. Reciprocal conjugation preserves the quartet, so |g₄|=1 and
g₃=g₄ conjugate(g₁). Substituting g₁=E₁−e₁ and
g₂=E₂−e₂−g₁e₁ in the product of the factors gives

    Eⱼ = E₂ eⱼ₋₂ + E₁(eⱼ₋₁−e₁eⱼ₋₂) + g₄ conjugate(E₁)eⱼ₋₃
         + eⱼ−e₁eⱼ₋₁+(e₁²−e₂)eⱼ₋₂
         + g₄(eⱼ₋₄−conjugate(e₁)eⱼ₋₃).

The penultimate line has nonnegative monomial coefficients. The two
differences on the first and last lines have nonpositive Laurent
coefficients on the torus. Bounding their moduli by evaluation at
twelve ones gives, for 3≤j≤8 and Bₕ=binom(12,h) extended by zero,

    |Aⱼ| ≤ C₀ |A₀| + C₁ |A₁| + C₂ |A₂|,
    C₂ = Bⱼ₋₂,
    C₁ = 12 Bⱼ₋₂ − Bⱼ₋₁ + Bⱼ₋₃,
    C₀ = Bⱼ − 12 Bⱼ₋₁ + 78 Bⱼ₋₂ + 12 Bⱼ₋₃ − Bⱼ₋₄.

In particular |A₃|≤376|A₀|+79|A₁|+12|A₂|. The independently verified
violation ratios at the two stated complex inputs exceed 18,493 and
2,921 respectively. [Monomial counts and independent physical Fourier checks](../audit/README.md#necessary-twelve-root-condition)

## Coverage of unbounded imaginary couplings

Choose scaled imaginary controls u,v. The ratio Aⱼ/A₀ is a polynomial
of total degree at most j, from the characteristic polynomial of the
16×16 linearization of det(I+sT⁻¹M+s²T⁻¹Tᵀ). Exact triangular Newton
interpolation over 45 integer pairs encloses its coefficients in Arb.
Joint reversal of u,v conjugates the coefficients. The three compact
charts use the unit square of scaled phases (with one sign fixed) and
the regions where |u| or |v| is largest and at least one. On each
outer chart homogenize Aⱼ to degree j with h=1/max(|u|,|v|).

Interval Bernstein subdivision proves that at each point at least one j
has |Aⱼ|² larger than three times the sum of the squared terms on the
right of its necessary inequality. The outer charts include h=0.
The near-pole proof covers the three charts with 1, 218 and 233 terminal
boxes. The ordinary-gap proof takes 3, 11 and 21. The exact covered
fraction in each chart is one. The independent rational Fourier checks
validate the point evaluations; the full chart proof uses Arb.
[Checker](quartic_ceiling.py) · [Near-pole coverage](near_pole_planes.json) · [Ordinary-gap coverage](ordinary_planes.json)

The same test excludes the full imaginary plane at the [faster
ordinary-gap input](../branches/faster_short.json). Its j=3 ratio
exceeds 8620 and the three compact charts close after examining 71
boxes. A separate interval calculation also allows the mass, both
physical L1/R1 fields and both real swap quadratures to vary
independently within ±1e−15 of the **long** ordinary-gap input while
covering every imaginary coupling. The transfer entries are bounded
by evaluating both mass endpoints. Indeed R′=−2R² and all entries of
R are positive, so every entry of −T decreases with mass. For the
resulting matrix intervals, seventeen roots of unity at each of four
radii recover all determinant coefficients by Cauchy interpolation.
Dividing them by det T at the centre gives a single common scale.
The three charts close in 5, 25 and 63 inspected boxes; the radius
is a conservative verified half-width. [Third full-plane certificate](../branches/faster_exclusion.json) · [Positive-width coverage](ordinary_tube.json)

```sh
python quartic_ceiling.py ../flows/near_pole_five.json --phase-scale 0.01 --bits 2304 --output /tmp/pole-planes.json
python quartic_ceiling.py ../branches/ordinary_five.json --phase-scale 0.0001 --bits 1024 --output /tmp/ordinary-planes.json
python quartic_ceiling.py ../branches/ordinary_five.json --phase-scale .0001 --bits 512 --mass-radius 1e-15 --control-radius 1e-15 --direct-radii 1e-6 .0001 .01 1 --output /tmp/ordinary-tube.json
```
