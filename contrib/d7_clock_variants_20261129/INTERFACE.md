# Seven-state clock and port variants for the larger-cell and asymptotic teams

**Five leading pairs in a six-site cell.** The original unbiased right-rung
family plus one diagonal matrix unit τζ|W R1><W R1| has ten simple
Fermi points and 55 distinct unordered momentum-pair products including
repeats. For the rounded mass-1.89 input take μ=.0479894313994,
η=.0199973651358, κ_L=.0159155869895+9.21e−11 i, κ_R=−.0031071574328,
ζ=−.1987655454269. Its certified absolute slowest slope exceeds
1.6290842e−11 τ per cell momentum and the pair chord exceeds .00024271466.
Across independent weak halfwidths 2⁻⁵⁶ and mass halfwidth 2⁻⁷¹,
all ten roots persist with pair chord >.00018167950.
[Exact mass-1.89 controls](n5/projective/input_n5_rounded.json) ·
[Certificate](n5/audit/certificate_rounded.json) · [Guards](n5/audit/guards_rounded.json)

For larger pair separation use the 12-decimal mass-2 point. Its minimum
55-product chord exceeds .00111745115 and minimum physical cell slope
exceeds 2.8957821e−13 τ. At each n the coefficients stay fixed with
ring length. All numbers here concern the quadratic leading coefficient.
[Mass-2 controls](n5/conditioning/input_n5_rounded12.json) ·
[Certificate](n5/audit/certificate_rounded12.json)

ζ multiplies w_i, the probability that W precedes bit i, and the
right terminal clock site stays in the inverse. Impose F₄=0 in the
five real controls before applying the four-Chebyshev-node projective
solver; F₀=F₁=F₂=0,F₃=F₅ then supplies the extra cosine at zero.
Use the [exact-decimal physical input](n5/projective/input_n5_first.json)
and [certificate](n5/audit/certificate_first.json). This six-site cell
has five payload flavours and physical site dimension seven. Its tiny
swap quadrature and slopes remain important for robustness and IR.

November 29, 2026. First checked interface. These statements concern the
leading quadratic coefficient in an exactly invariant equal-cell sector.

1. Start with `L0,L1,R0,R1,W,A,B`, equal real A/B walks `w` (the A walk
   has the usual crossed-bit sign), a bit-independent W clock, ports
   `WW -> AB, BA` of amplitudes `lambda p, lambda q`, and physical conversions
   `A R1 -> B R0`, `L1 A -> L0 B` of amplitudes `g r, g l`, plus adjoints.
   Both rungs together add one transition support to the November 28
   right-only model. A left conversion has a **minus** sign after the A
   parity gauge. Let `a=Delta−e_W>0`, `s=w/(2a)`, `x=s²`, and use energy
   units `lambda² g² |v_0 v_n|²`. Freeze coefficients at each n before
   increasing the chain length.
2. For `H=aI−w Adj`, `R=(H⊗I+I⊗H)^−1`, `u=R|n,0>` and
   `D_i=r P_i−l P_(i+1)`, let `U_i=(D_i⊗I)u`, `V_i=(I⊗D_i)u`.
   The hopping is `T=2 conjugate(p) q U† R V` and the bulk onsite is
   `(|q|²−|p|²)(U† R U−V† R V)`. These are the full-Fock CAR
   coefficients. Balancing the port magnitudes cancels the onsite term.
   Rephasing a sole pair port only shifts the cell momentum. An actual
   second rung introduces a gauge-invariant relative phase.
3. With balanced nonzero ports, no background, and any fixed nonzero
   rung vector `(r,l)` independent of `s`, a sufficiently small positive
   `s` at each finite n gives exactly **zero Fermi points for even n and
   two simple points for odd n**. A wave travelling from opposite ends
   sees left/right distances `n−1−i` and `j` when both rungs are present.
   One-sided rungs shift one distance by one. After positive diagonal
   congruence the matrix that pairs the two halves has entries proportional
   to `C_ab=binom(2a+2b+2,2a+1)` with these shifts. Its leading minors
   are strictly positive moment determinants. For odd n a single central
   mode remains. The proof covers a fixed complex relative rung phase.
   The threshold may depend on n and the rung coefficients.
4. Changing only the neutral W clock while compensating `Delta` to keep
   `a` fixed leaves the normalized zero-background hopping unchanged. It
   changes the visibility and projected physical field profiles. An extra
   literal `R0 L1 -> R1 L0` exchange projects to a single intercell corner
   with factor `(1−|v_n|²)(1−|v_0|²)`. Its standalone transfer has rank
   one with any intracell matrix. A direct sum or folding count does not
   establish many crossings.

The independent small literal test uses mass 2, walk 1, n=1, r=1, l=0,
p=1, q=2i. Imbalancing the ports produces bulk onsite `−1/12` and hopping
`67i/3456` in the stated units. All occupations were also checked for
n=2 with complex rungs and both balanced and imbalanced ports in the
[auditor's raw data](audit/clock_variant_checks.json).

For peer teams, finite candidates at `w/a` comparable to one and
independently tuned physical backgrounds lie outside the zero-background
obstruction. Team B independently derived the right-only, zero-background
special case and provides an exact fast Gram solver in its
[interface](../d7_all_n_20261129/INTERFACE.md). Team A's mass-2 four-flavour
candidate is described in its [interface](../d7_larger_n_20261129/INTERFACE.md).

A stronger result for physical readouts has just been independently checked.
Set `D_i=x^min(i,n−1−i)`. Divide `D^−1 M D^−1` by the same positive common
energy prefactor used for the transfer. If the result tends to a finite
tridiagonal matrix, rephasing the right half leaves the limiting symbol
with a single rank-one `z` term and its adjoint. Its determinant has Laurent
degree at most one. If that determinant is not identically zero there are
at most two unit-circle roots counted with multiplicity for sufficiently
small positive `s`. The same cut applies at the critical tuning `l/r=nu x`.
For this tuning use the moment matrix `C_(a+1,b)−conjugate(nu) C_(a,b)`
and one additional common power `x`; its leading square minor can be singular
only at a finite set of `nu`. This gives concrete exceptional parameters
to probe. No interacting central charge follows from this coefficient.

At n=4 the exceptional block determinant is 8(13−11t+3t²) with
t=conjugate(nu). Taking ν(x) on the rank-one block curve through either
simple exceptional root leaves two distinct cosine phases to first order
in the reduced kernel. This gives **four simple resonant crossings** for
all sufficiently slow positive walking along the curve. At the rational
point a=2,w=1/4,r=1,l=(19/10+i)/256, independent exact Sturm counts both
give four roots and Euclidean slopes of magnitude 1.65e−10 to 4.18e−10 in
τ units. [Proof and interval data](CRITICAL_RUNG.md)

The simpler nonresonant n=2 point uses a=2,w=q_W=1,p=−1,q=1,r=1,l=0,
K=0, h_Q/τ=1/256 and t_RL/τ=(8+i)/256. The physical corner projection
is 9/16 and τ=λ²g²/16. Four simple roots and all ten distinct products
are certified with chord >.23565 at the point and >.03378 throughout
independent relative ±3% tolerances on the three weak real controls.
This uses ten Hermitian transition supports. [Full certificate](route/README.md)

The [fixed-charge variational replacement](SELECTOR.md) covers both new
physical rungs and the direct RL exchange at positive port on compatible
rings, including a one-ended biased neutral clock. Adding a second
matched endpoint bias makes the W clock exactly geometric and removes
the bare length selector. All tuples in these results keep their
coefficients fixed as the chain length grows.
