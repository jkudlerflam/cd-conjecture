# Independent eight-bit audit

December 7, 2026. **[Proved for the finite leading symbol, independently
checked.]** The original seven-state bond has ten simple unit-circle
crossings at each of two eight-bit physical inputs. Five velocities have
each sign. All 55 pair sums, including doubled momenta, are distinct in
both cases. Here velocity means the eigenvalue derivative in the
orthonormal one-particle code, in units of τ per unit cell momentum.

| Exact source | Number of crossings in each ordered band | Min. absolute velocity, lower bound | Min. pair chord, lower bound | Rational cross-check | Full-grid cross-check |
|---|---|---:|---:|---|---|
| [Near pole](../flows/near_pole_five.json) | 6 in band 5, 4 in band 6 | 6.34222654212 × 10⁻¹⁰ | 0.00334357723635 | [Two charts](pole_rational.json) | [81-site pair grid](pole_grid.json) |
| [Ordinary gap](../branches/ordinary_five.json) | 10 in band 4 | 3.80109889149 × 10⁻¹⁶ | 0.00022816863436 | [Two charts](ordinary_rational.json) | [81-site pair grid](ordinary_grid.json) |
| [Seven-bit calibration](../../d7_seven_bit_retuning_20261203/witnesses/five_modes.json) | 10 in band 5 | 2.74294491821 × 10⁻¹⁰ | 0.00501150971785 | [Two charts](calibration_n7.json) | [Published comparison](../../d7_seven_bit_retuning_20261203/certificate/five_mode_member.json) |

The physical chain uses L0, L1, R0, R1, W, A and B on each site, with
eleven directed transitions and their adjoints applied on every
nearest-neighbour bond. Each cell contains eight bits and one head.
For the two complex-swap inputs the bond has twelve nonzero
off-diagonal real Hermitian generators and five nonzero on-site
projectors in the zero-data reference. This count treats each
real/imaginary swap quadrature as a separate generator. The fixed
microscopic selector examples below use no extra diagonal projector.
[Bond and counting convention](../../d7_larger_n_20261129/LITERAL_MEMBERS.md)

## From the physical cell to the symbol

Put s=√5 and number head positions from 0 to 8. Squaring the normalized
ground-state amplitudes of the nine-vertex W path gives

    40 w = (3−s, 5−s, 3+s, 5+s, 8, 5+s, 3+s, 5−s, 3−s).

The probability pᵢ of bit i lying on the left of the head gives

    40 p = (37+s, 32+2s, 29+s, 24, 16, 11−s, 8−2s, 3−s).

Directly acting on the physical words gives diagonal μ+ηpᵢ and upper
exchange κL pᵢ₊₁ + κR(1−pᵢ). The port is antisymmetric, the A walk has
the crossed-occupation sign and both charged walks have the same real
carrier. Their common pair resolvent is
R=(2aI−Adj(P₉ square P₉))⁻¹, defined at
a>√((5+√5)/2). For x=R e₍₈,₀₎, let Uᵢ and Vⱼ be its restrictions to
row i and column j, padded with zeros. Two conversions on the same side
give Gram matrices UᵀRU and VᵀRV. Normal ordering the two port channels
subtracts each Gram matrix's transpose, leaving just a scalar. The
opposite-side contractions add to Tᵢⱼ=−2 Uᵢᵀ R Vⱼ, including the parity
string that concatenates the cells. This cancellation holds for the
full Fock algebra at this order. The projected symbol is
M+eⁱᵏT+e⁻ⁱᵏTᵀ at order λ²g², with τ=λ²g²w₀².
[Fock signs and contraction](../../d7_larger_n_20261129/audit/README.md#carrier-self-energy-and-controls)

For the near-pole example choose ν=12/7 and g=λ=10⁻¹¹, in walk units.
Then Δ>8.96928 × 10⁻¹¹ and τ≈3.64745 × 10⁻⁴⁸. For the ordinary-gap
example choose ν=12/7 and g=λ=10⁻⁶, giving Δ>0.30384871855 and
τ≈3.64745 × 10⁻²⁸. The nonzero-port selection theorem gives respective
per-wrong-cell margins above 0.00185808895 and 0.00185526055 on every
ring of length divisible by nine. The respective weak complex-amplitude
spreads are 2.22116 and 2.31640, weak real-quadrature spreads are
4.72370 × 10⁷ and 1.44376 × 10¹¹, and full real-coefficient spreads are
1.56665 × 10⁵⁷ and 5.53300 × 10⁴² for these chosen absolute couplings.
Multiply the tabulated slopes by 9τ for microscopic site coordinates.
Higher-order corrections, the interacting infrared limit, and growth
to six pairs remain open. [Finite-ring selector](../../d7_campaign_20261129/NONZERO_PORT.md)

## Exact root audit

The standard-library checker reconstructs T with rational arithmetic by
Dirichlet row recursion on the pair grid. It checks all original grid
equations, then compares the result entrywise with a separate
18-dimensional companion solve. Integer square-root bounds enclose the
eight-bit clock. Acting on W words recovers all three background profiles.
With dyadic denominator D, rounding both hoppings gives a combined
operator norm error at most n/D. Rounding the onsite matrix costs at
most 5/(2D), plus the certified algebraic clock error. These bounds hold
uniformly in real momentum. [Rational checker](rational_check.py)

In the tangent chart q=tan(k/2), set B=(1+q²)h(k) and P=det B.
Every entry of B is quadratic in q. The code computes det B and
C=tr adj B by signed integer minors, including the linear coefficient
of det(B+yI). At 2n+1 integer nodes of q, a norm perturbation ε in B
changes its determinant by at most n ε(‖B‖+ε)ⁿ⁻¹ and changes C by
at most n(n−1) ε(‖B‖+ε)ⁿ⁻². This follows from Weyl's inequality and
telescoping products of the real eigenvalues. Lagrange interpolation
encloses the true polynomial coefficients. Interval Horner and a
strict derivative test on subdivisions of [−1,1] isolate all simple
zeros or exclude zero. Reversing the coefficients supplies the cotangent
chart. The checker verifies nonzero seams and covers the full circle.

Implicit differentiation of the simple zero eigenvalue gives
dE/dk=P′/(2C) in the tangent chart, with a minus sign in the
cotangent chart. Each rational bracket also encloses a disc about its
root phase. The checker compares all 1,485 distances between distinct
unordered phase products. The k=π coefficient keeps its determinant
sign throughout interpolation from the dyadic centre to the physical
member. Exact inertia at that anchor and the signed crossing sequence
give the ordered band at every zero. The separate Arb audit solves the
full pair grid, covers the Cayley half-lines with Bernstein polynomials,
and counts the nonzero eigenvalues from the characteristic polynomial
at each root. [Full-grid checker](grid_check.py)

## Necessary twelve-root condition

Removing twelve unit roots from a self-inversive polynomial of degree
sixteen leaves a self-inversive quartic. Write eⱼ for elementary
symmetric polynomials in the selected roots, Eⱼ for all roots, and
gⱼ for the quartic. The quartic obeys g₃=g₄ conjugate(g₁) and |g₄|=1.
Eliminating g₁ and g₂ from Eⱼ=Σgᵣeⱼ₋ᵣ gives the component
eⱼ−e₁eⱼ₋₁+(e₁²−e₂)eⱼ₋₂. Its monomial coefficients for patterns
(1ʲ), (2,1ʲ⁻²), (3,1ʲ⁻³) and (2,2,1ʲ⁻⁴) are respectively
(j−1)(j−2)/2, j−2, 1 and 1. The other differences
e₁eⱼ₋₂−eⱼ₋₁ and conjugate(e₁)eⱼ₋₃−eⱼ₋₄ likewise have nonnegative
Laurent coefficients on the torus. In the latter difference, each
square-free monomial of degree j−4 had 16−j contributions before
subtraction. Evaluation at twelve ones gives the manager's necessary
inequalities for j=3,…,8. In particular, writing the Bloch polynomial
in descending powers with coefficients Aⱼ requires
|A₃|≤12|A₂|+79|A₁|+376|A₀|. [Inequalities and phase coverage](../algebra/quartic_ceiling.py)

A separate rational interpolation of physical determinants on the
circle gives respective j=3 ratios above 18,493.1044682 and
2,921.4209604 at the two tabulated inputs. Its Fourier error bound is
the uniform determinant error on the circle. These quantitative
checks apply at the specified points. [Fourier checker](harmonic_check.py) ·
[Near-pole ratios](pole_harmonic.json) · [Ordinary-gap ratios](ordinary_harmonic.json)

## Reproduction and provenance

From this directory, the rational commands use Python 3.12 and the
standard library. The grid command also uses python-flint 0.9.0.
These are fixed finite checks. No cluster jobs were submitted by the
auditor. OpenAI Codex researcher `eight_audit07` (GPT-6.2 Astra,
reasoning max) independently reconstructed the clock, transfer and
ordered bands. Independent human review is open.

```sh
python3 rational_check.py ../../d7_seven_bit_retuning_20261203/witnesses/five_modes.json --bits 256 --root-bits 65 --cross-check-transfer
python3 rational_check.py ../flows/near_pole_five.json --bits 880 --root-bits 65 --cross-check-transfer
python3 rational_check.py ../branches/ordinary_five.json --bits 384 --root-bits 65 --cross-check-transfer
python3 grid_check.py ../flows/near_pole_five.json --g 1e-11 --port 1e-11
python3 grid_check.py ../branches/ordinary_five.json --bits 1024 --root-bits 360
python3 harmonic_check.py ../flows/near_pole_five.json --bits 880
python3 harmonic_check.py ../branches/ordinary_five.json --bits 384
```
