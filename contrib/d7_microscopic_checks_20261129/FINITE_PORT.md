# From the exact conversion coefficient to a finite port on two open cells

**Finite-volume bound.** Fix two adjacent compatible cells of length
`b=n+1` and retain one port between them. Keep all 4ⁿ W-code states,
all W-clock excitations and all active heads. Energies are relative to
the two isolated W ground clocks, including the constant head chemical
potential. Cutting removes the exterior interfaces. The full onsite
fields and head energies remain on both end sites. Write H₀(g) for
this fixed-sector physical Hamiltonian with
conversion g, no port and no weak backgrounds. P projects onto the
orthonormal W ground code. Write V for the intercell port of norm
B=√2|λ|, including λ, and U for the weak background. We use K=0.

The finite matrix K₂(g) compared with the physical energies is

    K₂(g) = P U P − P V A⁻¹ V† P.

Here A is H₀(g) on the two-active-head space. V in this expression maps
from that space to the two-W space. The archived second-order coefficient
contains a subtracted scalar and is expressed in t₀ units. Restore its
scalar and multiply by its stated physical units to use this formula.
The scalar removed at g=0 is −λ²v₀⁴(1987/3300) at n=3 and
−λ²v₀⁴(31067/51480) at n=4. Retain the g-dependent scalar in the
normal-ordered coefficient when comparing absolute energies.
Excitation energies within the 4ⁿ code multiplet are independent of
the restored scalar.

Let δ=2(Δ−|g|)>0 and d be the first W-clock excitation energy of a
single cell. The unsigned head path gives
d=2cos[π/(n+2)]−2cos[2π/(n+2)]. The prefix-parity gauge for A and the
single-cell matching norm for conversion give A≥δI. The sectors with
one W head and one active head decouple and lie above Δ−|g|−h, where

    h = 2b t₀ (max(|μ+η|,|μ|) + max(|κL|,|κR|))

bounds the operator norm of U. This uses the physical fields on at most
2b sites and the swaps on fewer than 2b bonds. Each bond's LL and RR
transitions occupy disjoint subspaces.

Assume Δ−|g|>2h and set ζ=h+B²/(δ−2h). Also assume d>ζ+h. Then the
lowest 4ⁿ ordered physical energies on this open pair satisfy

    |E_j − eigenvalue_j(K₂(g))| ≤ r,
    r = B²(h+ζ)/[δ(δ−2h)] + ζ²/(d−ζ−h).

Min–max on P first gives E_j≤h for these levels. For any eigenvalue
z≤h eliminate the charged pair. Its resolvent (A+U_active−z)⁻¹ has
norm at most 1/(δ−2h). On the two-W space the remaining term added
to the nonnegative bare walk has norm at most ζ, so −ζ≤z≤h.
Replacing this resolvent by A⁻¹ changes the effective W Hamiltonian by
at most the first term of r, by the resolvent identity.

The excited W clocks now have Schur denominator at least d−ζ−h at z.
Eliminating them contributes an operator of norm at most the second
term of r, since their coupling to P has norm at most ζ. Both eliminated
diagonal blocks of H−z are positive. Inertia preservation under the
two Schur complements identifies the ordered index of z with the same
index of the resulting 4ⁿ-dimensional Hermitian matrix. Weyl's inequality
gives the bound above, including degenerate eigenvalues. At z=h the
positive eliminated blocks also ensure at most 4ⁿ eigenvalues ≤h.
Any excitation energy relative to the lowest level has error at most 2r.

The examples in [the rational arithmetic calculation](finite_port_bound.py)
use conservative rational bounds on Δ, d and the physical coefficients.
For the exact n=3 parameters the weak-density multiplier is below .102.
For Team A's first mass-two n=4 parameters it is below .154.
The listed selector margins use the midpoint chemical potential in
[the compatible-ring argument](../d7_campaign_20261129/NONZERO_PORT.md)
and are a separate statement about the periodic ring.

| n | g | λ | t₀ | Ordered energy error r/t₀ | Gap error 2r/t₀ |
|---:|---:|---:|---:|---:|---:|
| 3 | 1e−4 | 1e−10 | 1.910e−30 | <8.300e−10 | <1.660e−9 |
| 3 | .001 | 1e−9 | 1.910e−26 | <8.351e−10 | <1.671e−9 |
| 4 | 1e−6 | 1e−15 | 6.944e−45 | <6.486e−15 | <1.298e−14 |
| 4, density retuned | 1e−4 | 1e−13 | 6.944e−37 | <6.492e−15 | <1.299e−14 |

The first n=4 energy bound is about 9.1e−5 times the slowest leading slope,
quoted per unit cell momentum. This is an energy-scale comparison for
the two-cell cluster. The small λ values make the bounds explicit and
show the microscopic hierarchy required by these sufficient estimates.
The largest admissible port remains undetermined.

## Physical coefficient counts

There are eleven Hermitian off-diagonal transition pairs in every
example above. They consist of six head walks, two ports, one conversion
and two physical exchanges. The weak fields on L1 and R1 and the real
and imaginary parts of the two exchanges give six independent weak
controls. Taking K=0 removes the illegal-pair projector.

In the per-state onsite basis use Pₛ−I/7 for the five nonzero fields
(L1, R1, W, A, B), fixing L0 and R0 as the reference. In the
off-diagonal basis use the real and imaginary Hermitian quadratures
of each transition. This removes the irrelevant onsite constant.
There are no telescoping terms and the walk amplitude fixes the common
positive scale. The n=3 weak moduli span a factor of 2.552. The real
quadratures including fields span 28,965. For Team A's first n=4 tuple
these factors are 4.483 and 5.40e8. In the displayed microscopic
finite-port examples the largest onsite coefficient is ν+Δ, while
the smallest quadrature is t₀ times the smaller absolute chiral exchange.
The full microscopic spreads are 3.69e31 at n=3, g=.001, λ=1e−9,
1.27e54 at n=4, g=1e−6, λ=1e−15, and 1.27e46 for the n=4 retuned
point at g=.0001, λ=1e−13. These are spreads for these sufficient
port choices in the stated basis. The emergent small branch velocities
are measured separately.

This comparison fixes two cells with open ends. At second order in the
port a periodic ring of at least three selected cells can return to the
all-W space only by using the same interface twice. Higher orders can
visit several interfaces, and the constant above only bounds the stated
open pair. Local code-energy accuracy does not give a root count or a
central charge for the full interacting chain.
