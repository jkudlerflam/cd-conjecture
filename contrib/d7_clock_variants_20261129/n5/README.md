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
Use a=2, Δ=2−2cos(π/7) and `τ=λ²g² w₀²`, with probabilities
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

The first exact-decimal tuple has μ≈.02431489937, η≈.00598784069,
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

The unmodified comparison is [Team A's original control
family](../../d7_larger_n_20261129/INTERFACE.md). No earlier selector
or infrared conclusion for a different clock is required for this
finite algebra.
