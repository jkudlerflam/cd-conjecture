# Six leading modes on seven physical states with one WR1 projector

December 7, 2026. **[Proved finite leading-band result, independently
interval-checked.]** At six bits per seven-site cell, the unbiased
clock with one extra WR1 projector has twelve simple Fermi points.
One imaginary coefficient on the existing RR exchange separates all
78 unordered pair products, including repeated indices. The physical
cell velocities have six signs in each direction. The minimum absolute
slope exceeds 2.7210122642e−18 τ, the minimum root chord exceeds
.24428746468 and the minimum pair-product chord exceeds .0050871208021.
Independent implementations used a square-grid ball resolvent and
an exact rational row-transfer computation with two half-angle charts.
[Exact 18-decimal inputs](points/six_chiral.json) ·
[Interval certificate](audit/six_chiral.json) ·
[Rational certificate](audit/rational_six_chiral.json)

**Seven payload bits also give six pairs.** On the same physical
supports, the 17-decimal seven-bit member has six right and six left
movers, with all 78 products distinct. Its slowest cell slope
exceeds 2.4414308807e−16 τ and the minimum pair-product chord
exceeds .00080413059716. All roots lie in the fifth-lowest band.
Here the sixth harmonic's amplitude exceeds the sum of all other
amplitudes by more than a factor of two. The two remaining
degree-fourteen roots have moduli about .00003180985 and 31436.81.
The six-pair lower bound holds at both sizes. [Physical seven-bit
input](continuation/seven_chiral.json) · [Independent certificate](audit/seven_chiral.json) ·
[Off-circle root bounds](audit/residual_seven_chiral.json)

The six-bit reciprocal construction gives twelve roots in the second-lowest ordered band.
At the first reciprocal input the lowest absolute physical cell
slope exceeds 3.7872850e−18 τ and the root chord exceeds .51763809.
The constant and first five determinant harmonics together have
amplitude below 1.987e−39 times the sixth-harmonic amplitude.
[Independent interval certificate](audit/reciprocal_first.json)

The first literal input rounds a 448-bit
six-node fit at mass 1.97368063923296435 to 56 significant digits.
The fitted determinant residual at the six cosines of `T₆` is below
6.2e−71 in units of `|det T|` before this final rounding.
[Literal controls](points/reciprocal_first.json)

## Model and search

Keep the previous seven physical letters L0,L1,R0,R1,W,A,B, equal
unit charged and neutral walks, the crossed-bit A sign, matched
antisymmetric WW ports of strength λ, and only the right conversion
A R1 ↔ B R0 of strength g. Physical fields on L1 and R1 are
τ(μ+η) and τμ. Directed exchanges L0 L1 → L1 L0 and R0 R1 → R1 R0
carry τκ_L and τκ_R. Add the single diagonal bond matrix unit
τζ|W R1⟩⟨W R1|. All terms are Hermitian after adding the reverse
exchanges and walks. Coefficients are one-site translation invariant,
nearest-neighbour, and fixed with ring length. The model uses eleven
Hermitian off-diagonal supports and one extra diagonal bond projector.
[Physical bond at five bits](../d7_clock_variants_20261129/n5/README.md)

For the (n+1)-site selected cell put θ=π/(n+2), w_j=2sin²((j+1)θ)/(n+2)
and τ=λ²g²w₀². The physical active gap is Δ=a−2cos θ>0. At leading
nonconstant transport order λ²g² the neutral-clock projection on the
full payload Fock space gives a quadratic symbol in τ units. Its
orthonormal one-particle matrix at cell momentum k is `M+zT+z⁻¹Tᵀ`,
z=exp(ik). The mass a enters the positive pair resolvent of two
charged (n+1)-vertex paths with source (n,0). Equal carrier masses,
the crossed-bit sign and the balanced ports cancel the net onsite
transport contribution. The background is tridiagonal,

    M_ii = μ + η Σ_(j>i) w_j + ζ w_i,
    M_(i,i+1) = κ_L Σ_(j≥i+2) w_j + κ_R Σ_(j≤i) w_j.

The lower diagonal is the complex conjugate. For every occupation
word, W immediately precedes bit i precisely at clock position i.
This gives the profile ζw_i with no independent orbital coefficients.
[Carrier derivation](../d7_all_n_20261129/COMPANION.md)

For real swaps the determinant has harmonics F₀+2Σ F_j cos(jk), with
F₆=det T. The identity F₅/F₆=Tr(T⁻¹ M) reduces the five real
controls to four on F₅=0. Setting F₄=0 fixes the radial scale, and
F₃=F₂=F₁=0 gives three homogeneous equations of degrees 3,4,5 in
projective three-space. A sign change in F₀ along a continuously
tracked mass branch locates a pure sixth harmonic. The root proposals
from the pencil are numerical. An independent fit solves the physical
determinant at six prescribed cosines, with analytic derivatives in
a and the five weak controls. [Projective search](projective/trace6.py) ·
[Physical six-node fit](fit6.py)

The 34-mass, one-CPU IAS sweep recovered 779 candidate directions and
15 tentative mass brackets. Ten initial tuples converged on the full
six-node equations. The requested scope is a finite leading-band
result. Eliminating the charged sectors uniformly in ring length,
controlling the induced interactions and establishing an unbounded
microscopic unitary compact Virasoro central charge remain open.
[Run and snapshot](data/d7wr-dec07-six-2130/verified.json)

## Precision, cost and the seventh pair

| Bits | Physical sites per cell | Active imaginary swap, in τ units | Spread of physical weak moduli | Spread of nonzero weak real quadratures | Certified minimum pair chord |
|---:|---:|---|---:|---:|---:|
| 6 | 7 | RR, 9e−17 | 45.4482 | 2.690e15 | >.0050871208021 |
| 7 | 8 | LL, 3e−16 | 136.7738 | 3.930e13 | >.00080413059716 |

Each chiral input uses five real weak controls and one imaginary
quadrature, besides the carrier mass and the strong parameters.
The literal weak coefficients used in the spread are μ+η, μ, κ_L,
κ_R and ζ, after cancelling τ. Both retain the original eleven
off-diagonal Hermitian supports (22 directed units), five nonzero
onsite projectors in the basis with zero diagonal reference at L0
and R0, and the one WR1 bond projector. Setting only ζ=0 at either
quoted chiral tuple leaves zero Fermi points. Separately retuned
original six- and seven-bit members have five certified pairs.
[Physical costs and deletion checks](physical_costs.json) ·
[Original six-bit result](../d7_larger_n_20261129/INTERFACE.md) ·
[Original seven-bit result](../d7_seven_bit_retuning_20261203/README.md)

At six bits, a sufficient simultaneous absolute halfwidth of
2.22e−22 on each of the seven weak coordinates and 6.5e−22 on the
mass retains twelve roots and pair chord >.00118087126. At seven
bits, the corresponding halfwidths are 2.3e−21 and 1.16e−20,
with pair chord >.00031584934. Rounding the six real numbers of the
seven-bit schedule to a common 16 decimal places gives eight Fermi
points. The 17-place schedule gives twelve.
[Six-bit stability box](audit/stability.json) ·
[Seven-bit stability box](audit/stability_seven.json) ·
[Rounding checks](continuation/README.md)

The seven-bit reciprocal determinant factors at an exact six-node
solution as a constant times T₆(x)(x−x₇), x=cos k.
Its remaining cosine is x₇=−Tr(T⁻¹M)/2. The Jacobian of the six
T₆ node equations with respect to (a,μ,η,Re κ_L,Re κ_R,ζ) is
nonsingular throughout a box of halfwidth 1e−22 around the
high-precision seven-bit centre. Interval Newton proves a unique
six-node solution there. A nested box puts its x₇ above
15718.40273525. Holding those six cosines fixes all six real
parameters locally. A further independent control would supply a
direction to vary x₇ while holding the six fixed, subject to a
nonzero response. Other choices of the six cosines and other
physical branches remain possible. [Rank proof](RANK.md)

For the two chiral inputs choose g=1/10, λ=1/1024, K=0 and the
midpoint head potential ν for the selected cell length. The original
compatible-ring sector proof allows τ|ζ| in the local background
budget. Its per-wrong-cell energy margin exceeds .00433544 for
six bits and .00168705 for seven, in unit-walk energies. These
choices are fixed with physical chain length. At these selection
witnesses the full microscopic real-quadrature spreads are about
1.48e27 and 9.21e26. Control of the interacting spectrum within
the selected sector at finite (g,λ) remains open. The cell velocities
quoted above convert to derivatives with respect to microscopic
wave number by a factor n+1 at unit site spacing.
[Finite physical inputs and inequalities](physical_costs.json) ·
[WR1 compatible-ring proof](../d7_campaign_20261129/NONZERO_PORT.md)

The dominant determinant index rises from five to six on this one
extra support. It stays at six in the seven-bit chiral example. In
a separate large-mass regime we extend the four-root cap to
diagonal fields which may grow sublinearly in 1/u in the normalized
units. This gives a restriction on a family of schedules at each
fixed n. [Hypotheses and proof](HIGH_MASS.md)

## Reproduction and provenance

Use Python 3 with NumPy, SciPy and python-flint 0.9.0. The Typhon
recipe enumerates all search inputs and uses one CPU, 2 GB and a
five-minute limit. Search, independent root audit and source record
belong to the GPT-6.2 Astra Max team listed in [PROGRESS.md](PROGRESS.md).
[Run, replay and allocation](RUNS.md) · [Independent checks](audit/README.md)
