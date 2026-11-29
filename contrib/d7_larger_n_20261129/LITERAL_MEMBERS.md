# Literal nearest-neighbour members on seven physical states

Take the ordered on-site basis (L0,L1,R0,R1,W,A,B). An entry in the
following table is the coefficient of |output⟩⟨input|. Add its adjoint,
and use the same table on every bond of the physical ring.

| Input | Output | Coefficient |
|---|---|---:|
| W Rj | Lj W | −1, j=0,1 |
| A Rj | Lj A | −(−1)^j, j=0,1 |
| B Rj | Lj B | −1, j=0,1 |
| W W | B A | λ |
| W W | A B | −λ |
| A R1 | B R0 | g |
| L0 L1 | L1 L0 | τ κL |
| R0 R1 | R1 R0 | τ κR |

Add half the on-site operator from each endpoint of the bond. Its
energies on the ordered physical states are

    (0, τ(μ+η), 0, τμ, ν, ν+Δ, ν+Δ).

An optional penalty K projects on the four LR pairs. Here K=0.
The optional WR1 projector also vanishes. In the on-site projector and
directed off-diagonal matrix-unit basis, there are 22 directed
off-diagonal units and five on-site projectors. In a real Hermitian
basis, the two-phase example has 13 nonzero off-diagonal generators,
and the one-phase example has 12. Six of those generators are walks.
The two diagonal L/R fields and real/imaginary parts of the two swaps
give six adjustable real weak controls before any is set to zero.
Grouping identical coefficients, including ν+Δ on A and B, leaves the
listed operator counts intact.

## Complete fixed coefficients

Here are two particular choices that place the chain in the intended
length sector on compatible rings and produce the certified leading symbols.
The absolute port and conversion strengths are illustrative. The finite
crossing certificates use the displayed leading order.

| Quantity | Four flavours | Five flavours, one phase |
|---|---|---|
| Source for μ,η,κL,κR | [mass-two input](audit/input_n4_first.json) | [mass-two input](audit/input_n5_one_chiral.json) |
| Fixed g and λ in walk units | 10⁻⁶ each | 10⁻⁶ each |
| ν | 5/4 | 3/2 |
| Δ | 2−√3 | 2−2 cos(π/7) |
| w₀ | 1/12 | 2 sin²(π/7)/7 |
| τ | λ²g²w₀² | λ²g²w₀² |
| Weak complex matrix-unit spread | 4.482635 | 5.18053 |
| Weak real-generator spread | 5.40261e8 | 5.9600754e6 |
| All nonzero real-coefficient spread in this basis, rounded | 1.25440e36 | 5.86943e34 |

The full spread divides the largest physical coefficient ν+Δ by τ
times the smallest nonzero weak real quadrature. Both vacuum data
levels are the zero of energy, and the common positive walk scale is
one. The full spreads depend on the displayed choice of g and λ.
A generic member with K=0 and the common walk magnitude fixed has ten
free real parameters before a member's numerical choices are imposed.
These include ν, Δ, g, λ and the six weak controls. Setting one exchange
quadrature to zero removes one real parameter.

For the stated head potentials the coordinator's nonzero-port selection
bound has σ>0.0045, γ>0.00064 for both examples. The maximum field plus
maximum swap is less than 2τ, with τ<10⁻²⁴. Also Δ>|g|.
The comparison therefore places the ground state in the union of the
translated, length-(n+1) tilings on every ring of a multiple of n+1
sites. The same coefficients apply at every ring size. Dressed Fermi
momenta, corrections of higher order in the port, and the infrared
limit of the interacting selected sector require additional estimates.
[Nonzero-port length comparison](../d7_campaign_20261129/NONZERO_PORT.md) · [Literal bond implementation](../unbounded_smaller_d_20261128/candidate_checks/bond7_background.py)

## Six-flavour five-pair example

In the same rule table use the [six-flavour one-phase source](audit/input_n6_chiral.json),
ν=8/5, g=λ=10⁻⁶, K=0, Δ=2.036580773717873−2cos(π/8) and
w₀=(2−√2)/16. The literal weak complex-amplitude and real-quadrature
spreads are 18.2713 and 7.57138e12. The full real coefficient spread at
these fixed couplings is about 1.33453e41. For b=7 the two adjacent
length excesses exceed 0.01042 and 0.00376, respectively. The
corresponding adjacent density gaps each exceed 0.00047. Thus the
same nonzero-port selector applies on compatible rings. The certified
leading symbol has five Fermi pairs in its lowest physical band.
[Ten-root certificate](audit/certificate_n6_chiral.json)

The five-flavour [deleted RR exchange](audit/input_n5_one_swap.json)
uses exactly the same table after its final row is removed. It has
ten Hermitian transition supports, or twenty directed off-diagonal
matrix units, plus the on-site projectors. The sole remaining exchange
has two real quadratures. Both L1 and R1 fields are present.

At n=6 the balanced pair of phases in `audit/input_n6_balanced.json`
keeps the same eleven supports and uses both imaginary quadratures.
Keeping the illustrative g=λ=10⁻⁶ and ν=8/5 reduces the full
real-coefficient spread from 1.33453e41 to about 1.40182e39. Its
weak real-quadrature spread is about 7.95e10. [Two-phase source](audit/input_n6_balanced.json)
