# Opposite-momentum pair transfer at physical d=7 and n=6

**All ten distinct transfers between the five opposite-momentum pairs
are strictly nonzero.** This uses the reciprocal point with four real
weak coefficients and spread 18.2713. Its weak fields and exchanges
are much less disparate than the one-phase example with a 10⁻¹⁴
imaginary exchange and spread 7.57139e12. The two seeds have different
momentum resonance properties. The overall walk, port, conversion and
weak-background energy scales still enter both Hamiltonians.
[Team A's physical inputs and root certificates](../d7_larger_n_20261129/INTERFACE.md).

Use unit head walk, carrier mass 2.036580773717873, μ=.0757138454526473,
η=−.01417061978855009, κL=.058813128188646854 and κR=.004143871117145559.
Both exchanges are real. The cell has seven physical sites and six
payload bits. The endpoint probability v₀²=(2−√2)/16 yields
t₀=λ²g²v₀⁴. Δ=2.036580773717873−2cos(π/8).

## Signed transfer matrix

Order channels by increasing positive k and pairs as (+k,−k).
The entries below are the coefficient Γ in units of **10⁻⁵**. The
Hamiltonian vertex per cell is g²t₀Γ. For box-normalized Bloch waves
at allowed momenta on a periodic ring of M cells, summing translated
interfaces gives the momentum-conserving matrix element g²t₀Γ/M.
The table evaluates the vertex at the infinite-lattice one-body roots.

| Channel | 1 | 2 | 3 | 4 | 5 |
|---:|---:|---:|---:|---:|---:|
| 1 | +2.428824 | +5.392471 | +6.823799 | +5.690241 | +1.726778 |
| 2 | +5.392471 | +11.986437 | +15.205805 | +12.702618 | +3.860613 |
| 3 | +6.823799 | +15.205805 | +19.391242 | +16.260017 | +4.957386 |
| 4 | +5.690241 | +12.702618 | +16.260017 | +13.670896 | +4.177313 |
| 5 | +1.726778 | +3.860613 | +4.957386 | +4.177313 | +1.278797 |

The smallest off-diagonal entry exceeds 1.72677846593e−5 and the
largest is below 1.62600165436e−4 before multiplying by g²t₀. The
widest rigorous entry enclosure has width 8.10e−16. [Signed rational
enclosures](data/cooper_bounds/cooper_n6_interval.json).

For a normalized Bloch spinor u on the six orbitals, choose
u(−k)=conj(u(k)), which follows from h(−k)=conj(h(k)). On the
two-cell cluster put J=(u,eⁱᵏu). The canonical two-particle source
in orbitals a<b has entries Fₐᵦ=Jₐ conj(Jᵦ)−Jᵦ conj(Jₐ).
There is no further square-root normalization in the orthonormal
basis created by c†ₐc†ᵦ. Normal ordering subtracts the vacuum and
the one-particle Fock lift from the two-particle port kernel. Its
leading two-body matrix W₄ gives Γᵢⱼ=Fᵢ†W₄Fⱼ. The phase of u(k)
cancels. Reversing the creation order of a single channel flips the
corresponding row and column. Complex conjugation interchanges the pair
momenta, so reciprocity permits a real transfer matrix.

## Physical velocities

The slopes are derivatives with respect to cell momentum, in units of
t₀. Slopes at the opposite momenta have the opposite signs. Original-site
velocities are seven times the tabulated slopes times t₀.

| Channel | Positive k | Signed slope / t₀ |
|---:|---:|---:|
| 1 | .357852171578 | −2.0432279504e−16 |
| 2 | .896885708359 | +2.0144675884e−16 |
| 3 | 1.620467516782 | −1.9069867993e−16 |
| 4 | 2.146459728423 | +1.8688191879e−16 |
| 5 | 2.882627840374 | −1.8087697216e−16 |

The physical binary64 hopping agrees with the high-precision reference
to 1.07e−17 t₀ per entry, yet a root energy offset of 2.58e−17 t₀ is
material at these slopes. We used the published rational tangent and
cotangent root brackets for the Bloch projectors. The 45- and 80-digit
physical projection checks agree in the displayed transfer entries.
[Literal projectors, slope residuals and convergence](literal/n6_cooper.json).

Only occupations zero, one and two are needed for the normal-ordered
two-body vertex. The 79 code states yield a 66 by 66 matrix on
two-particle states. The largest protected intermediate charge block
contains 17,836 active words. The literal solve had zero leakage and
relative residual below 1.58e−15. The independent 120-bit grid Green
calculation bounds the inverse error by 1.97e−34 and the W₄ norm error
by 9.75e−30. These are leading λ²g⁴ coefficients. The infrared flow
of these resonant pair transfers and the microscopic central charge
remain open. [Physical run](data/cooper/) · [Interval run](data/cooper_bounds/).

A third implementation propagated just the five antisymmetrized pair
sources using a sine-product Green function, and independently removed
their vacuum and one-body contributions. It used 65-decimal-digit
one-body Bloch geometry and binary64 many-body contractions. All 25
entries fall inside the stated signed intervals. The largest deviation
from the interval calculation's central value is 1.46e−16. Entrywise
positivity settles the selection-rule question. The signs of the
smallest eigenvalues of the transfer matrix are unresolved here.
[Direct contracted-source audit](data/cooper_audit/n6_cooper_audit.json).
