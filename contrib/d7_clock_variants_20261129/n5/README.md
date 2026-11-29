# Five nonresonant leading modes on seven physical states

November 29, 2026. **[Proved finite leading-band result. Independent
cubic-clock interval certificate.]** There is a literal Hermitian,
one-site translation-invariant nearest-neighbour seven-state bond with
five payload bits per selected cell whose leading full-Fock quadratic
symbol has ten simple Fermi points. All 55 unordered pair products,
including repeats, are separated. The construction adds one diagonal
two-site matrix unit to the original unbiased walk, signed ports,
right-only conversion, two data fields and independent LL/RR swaps.
This yields five pairs of free Fermi points at n=5. Arbitrary growth
and the interacting microscopic unitary compact Virasoro c remain open.

## Microscopic map

Use the previous physical basis L0,L1,R0,R1,W,A,B, equal unit walks
with the usual A crossed-bit sign, WW→BA,AB ports +λ,−λ and the sole
conversion A R1→B R0 of real strength g. The target cell has six sites.
Use carrier mass a, Δ=a−2cos(π/7)>0 and `τ=λ²g² w₀²`, with probabilities
`w_j=(2/7)sin²(π(j+1)/7)` for j=0,…,5. In addition to the original
fields/swap controls, add exactly

    τ ζ |W R1><W R1|.

When the W head is at j, this projector reads the next bit. The
terminal W cannot see a letter R in a neighbouring legal cell.
Projection gives `τ ζ Σ_(j=0)^4 w_j n_j` on all 32 payload words.
The physical fields on L1 and R1 are τ(μ+η), τμ, and the directed LL
and RR swaps are τκ_L,τκ_R. Equal carrier masses and balanced ports
retain the leading onsite cancellation before these weak controls are
added. The full symbol in τ units is `M+zT+z⁻¹Tᵀ`, where

    M_ii = μ + η Σ_(j>i)w_j + ζ w_i,
    M_(i,i+1) = κ_L Σ_(j≥i+2)w_j + κ_R Σ_(j≤i)w_j.

The source uses the right-only point (n,0) on the charged path product.
All other entries of M vanish except Hermitian conjugates. The new
profile increases the dimension of the physical control space because
w₂=w₃ while the L1 cumulative weights there differ and w₀≠w₁.
The [physical bond constructor](bond_wr1.py) and
[full-Fock projection and band certificate](audit/certificate_first.json)
record the actual identification.

## Finding and certifying the first member

For real controls write the determinant harmonics as
`F₀+2Σ_(j=1)^5 F_j cos(jk)`. The leading harmonic F₅=det(T)
is nonzero. The linear identity `F₄/F₅=Tr(T⁻¹ M)` gives a
four-dimensional kernel in the five real controls. Restrict the
four-node projective calculation to that kernel. Imposing
`F₀=F₁=F₂=0, F₃=F₅` leaves the determinant proportional to
`cos(5k)+cos(3k)=2cos(k)cos(4k)`, supplying a fifth cosine at zero.
The reduced homogeneous equations have degrees 3,4,5. The numerical
projective search need only recover one real branch. We polished the
solutions in the five original controls at 76 decimal digits, then
added an imaginary component on one existing swap. These search steps
are independent of the exact a posteriori root certificate.
[Projective code](projective/search.py) and
[first recovered branch](projective/local_pilot.json).

At mass 2 the first exact-decimal tuple has μ≈.02431489937, η≈.00598784069,
κ_L≈.00571254589+2.427883171269841e−12 i, κ_R≈−.00085955666
and ζ≈−.09514488311. **Use the exact input rather than these display
roundings.** The independently rebuilt checker used rational path
resolvents and an enclosure for 2cos(2π/7), a root of
`t³+t²−2t−1`. At 320 clock bits and 80 root bits, both half-angle
charts certify all ten simple roots and exhaust the degree. Root
chord >.26730598, pair-product chord >.00026619858 and minimum
absolute orthonormal cell slope >7.6725190e−13 in τ units.
[Exact physical controls](projective/input_n5_first.json),
[certificate](audit/certificate_first.json).

The first tuple uses eleven Hermitian off-diagonal supports (22 directed
units), five onsite projectors and one new two-site diagonal projector
with K=0. It activates one imaginary quadrature on LL. The weak real
quadrature spread in the displayed literal basis is about 3.92e10.
Very small physical slopes and fine numerical control remain material.
An explicit finite **sector-selection** witness chooses g=1/8 and
λ=1/512 with fixed ν≈1.454813 for all compatible chain lengths.
Adding τ|ζ| to the original per-site weak budget gives a sufficient
wrong-cell margin greater than .00650. This controls cell lengths.
The spectral effect of higher conversion and port orders at these
finite g,λ requires separate matching. [Witness](projective/selection_first.json)

Continuing the original eight-root anchors with ζ free followed 18
paths at masses 1.89,2,2.1, with 3,780 accepted steps; the closest
observed absolute fifth cosine was 26,185.49. This is a bounded search,
and the positive member above was found on a separately located branch.
Varying ζ alone at the original controls also fails exact harmonic
necessary conditions. [Fixed-control exclusions](audit/zeta_slice.json)

## Two rounded schedules

The mass-1.89 row below has the largest certified slowest slope among
our four exact inputs. The 12-decimal mass-2 row gives the largest
minimum separation of the 55 pair products. These distances are
chords on the unit circle. Each zero lies in the second-lowest ordered
band, with one negative and three positive spectator eigenvalues.
Velocities use the orthonormal symbol and cell momentum. For unit
physical site spacing, multiply the tabulated slope by 6τ to obtain
the leading velocity per microscopic wave number.

| Exact source | Minimum root chord above | Minimum pair chord above | Minimum absolute cell slope in τ units above |
|---|---:|---:|---:|
| [Mass 1.89, 13 decimal places](projective/input_n5_rounded.json) | .19773096 | .00024271466 | 1.6290842e−11 |
| [Mass 2, 12 decimal places](conditioning/input_n5_rounded12.json) | .08932463 | .00111745115 | 2.8957821e−13 |

The mass-1.89 input is exactly μ=.0479894313994, η=.0199973651358,
κ_L=.0159155869895+9.21e−11 i, κ_R=−.0031071574328,
ζ=−.1987655454269. Both rows use six nonzero weak real coordinates.
The literal weak moduli at mass 1.89 have spread 63.9703, while
resolving the Hermitian real and imaginary quadratures gives 2.159e9.
One simultaneous sufficient box has independent absolute halfwidth
2⁻⁵⁶ on all seven weak coordinates and 2⁻⁷¹ on the carrier mass.
All ten roots persist there and the pair-product chord exceeds
.00018167950. [Point certificate](audit/certificate_rounded.json) ·
[Interval guards](audit/guards_rounded.json)

For the literal length-selector example, take g=1/16, λ=1/512,
ν≈1.4548129634 and K=0 at mass 1.89, fixed on every compatible ring.
Here τ≈4.3109950e−11, the excess per wrong cell exceeds .0065085
in walk units, and the ratio of largest to smallest nonzero real
quadrature across the full microscopic Hamiltonian is about 3.89e20
in the stated basis. The strong hierarchy and small velocities
limit the usefulness of the example for finite-coupling matching.
[Literal matrix and scales](projective/selection_rounded.json) ·
[Compatible-ring proof including WR1](../../d7_campaign_20261129/NONZERO_PORT.md)

For mass 2 the shorter input uses one imaginary LL coefficient of
10⁻¹². Simultaneous nearest rounding of the five real controls with
the swaps kept real gives ten roots at each of 12–17 decimal places
and zero at each of 7–11. Allowing four controls to readjust to
preserve the four Chebyshev cosines gives ten roots at readout
changes of ±10⁻⁶, and eight at ±3×10⁻⁶ around the original real centre.
The rounded chiral point and the compensated reciprocal path are
separate tests of physical tuning. [Conditioning proof](conditioning/README.md) ·
[Chiral certificate](audit/certificate_rounded12.json) ·
[Literal selection witness](projective/selection_rounded12.json)

The three-mass projective calculation found 16, 11 and 21 real
candidate branches at masses 2, 1.89 and 2.1. Numerical chiral scans
on 14, 9 and 14 of these, respectively, found ten roots. The four
inputs in the audit have exact certificates. [IAS accounting and
precision](../RUNS.md) · [All four certificates](audit/README.md)

The original support family also has a five-pair certificate with
six bits per seven-site cell. The WR1 variant uses five bits per
six-site cell and one extra physical bond projector. These two
finite witnesses use different controls. A growing sequence or
control of the interacting thermodynamic spectrum would require
additional arguments. [Original-family results](../../d7_larger_n_20261129/INTERFACE.md)
