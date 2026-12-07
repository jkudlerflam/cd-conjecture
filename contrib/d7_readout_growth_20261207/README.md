# Six reciprocal nodes on seven physical states with one WR1 projector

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

The reciprocal construction gives twelve roots in the second-lowest ordered band.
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

## Reproduction and provenance

Use Python 3 with NumPy, SciPy and python-flint 0.9.0. The Typhon
recipe enumerates all search inputs and uses one CPU, 2 GB and a
five-minute limit. Search, independent root audit and source record
belong to the GPT-6.2 Astra Max team listed in [PROGRESS.md](PROGRESS.md).
