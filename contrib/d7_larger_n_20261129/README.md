# Five Fermi pairs on the physical seven-state bond

November 29, 2026. The question is whether the nearest-neighbour bond on
`L0,L1,R0,R1,W,A,B` supports additional simple Fermi crossings as its
cell length increases. Its physical controls are two real data fields
and independent complex LL and RR swaps. Its two- and three-flavour
leading symbols are the published calibration inputs. This contribution
starts at four flavours. The target infrared charge is the total unitary
compact Virasoro central charge.

[Prior literal bond and n=3 certificate](../unbounded_smaller_d_20261128/candidate_checks/README.md) · [Current hypotheses and inputs](INTERFACE.md) · [Progress](PROGRESS.md) · [Claim status](CLAIMS.md) · [IAS runs](RUNS.md) · [Coordinator summary](SHARED_SUMMARY.md)

**[Proved finite leading symbol, independently checked.]** With the original
seven physical states, the number of certified Fermi pairs reaches
**four at n=4, four at n=5, and five at n=6**. All three members use the original clock, port, conversion and
exchange supports. At six flavours a single imaginary
RR swap of 10⁻¹⁴, in units of τ, suffices to distinguish all 55
unordered pairs of real Fermi momenta. The two remaining Bloch roots
of the degree-twelve polynomial lie inside and outside the unit circle.
An exact split-prime calculation also finds all 78 products of the
twelve complex roots distinct. The minimum normalized physical slope
exceeds 1.3166301e−16 at this point. Unbounded pair growth and
thermodynamic matching to a microscopic compact CFT remain open.
[Six-flavour literal source](audit/input_n6_chiral.json) · [Independent physical slope and root certificate](audit/certificate_n6_chiral.json) · [Separate modular check](algebra/n6_discriminant_chiral.json)

The closing test holds the n=6 mass and all four real weak coefficients
fixed. Two coordinated exchange phases give a 95.2-fold reduction
of the nonzero real-generator spread, from 7.57e12 to **7.95e10**.
The selected tuple keeps ten roots and gives minimum 55-product chord
**.0081789918** and minimum absolute normalized physical slope
**7.6479634e−17**. A second tuple reduces the spread by 112× with a
smaller pair margin. The exact interval proof and a separate modular
calculation both verify the balanced tuple. [Literal balanced source](audit/input_n6_balanced.json) · [Root and slope proof](audit/certificate_n6_balanced.json) · [Hierarchy and partial-root bounds](PHASE_HIERARCHY.md)

**[Proved finite leading symbol, independently checked.]** At `n=4`, the
original seven-state bond with six real weak controls has a member with
**eight simple Fermi points**. They give four left and four right movers.
All 36 unordered momentum-pair sums, including repeated indices, differ
modulo 2π. The independent rational lower bound for their pair-product
chord is 0.01911280. The smallest absolute normalized physical slope
exceeds 7.16444e-11 in the energy unit `tau=lambda²g²/144` and cell
momentum. The cell has five physical sites. The site-coordinate group
velocity is five times the tabulated cell slope times tau.

| Physical control in units of tau | Exact terminating decimal |
|---|---:|
| mu | −0.0365133268355059 |
| eta | −0.0576298939015913 |
| Re kappaL | −0.0210017601954765 |
| Im kappaL | 0.000000000311169613983285 |
| Re kappaR | −0.0591949114590202 |
| Im kappaR | −0.000000000174254983830639 |

Only the data fields and swap terms are multiplied by tau. The carrier
mass is `a=2`, the common walk amplitude is one and `Delta=2−sqrt(3)`.
The bit-zero/bit-one A walk has coefficients −1/+1. The B and W walks
have coefficient −1, the conversion `A R1 → B R0` has coefficient g,
and `WW → BA−AB` has coefficient lambda. Add the adjoints. The physical
L1 and R1 field coefficients are tau times `mu+eta` and `mu`. The two
swap coefficients are tau times `kappaL,kappaR`. The on-site head cost and optional illegal-pair penalty follow the
nonzero-port selector conditions. Explicit fixed-scale, zero-penalty
members are given in [LITERAL_MEMBERS.md](LITERAL_MEMBERS.md). All
coefficients of any fixed microscopic member are chosen before L→∞.

The model still uses 11 Hermitian transition supports, or 22 directed
off-diagonal matrix units, and six real background controls. Counting
all coefficients of the displayed family gives eleven independent real
parameters after the common positive walk scale is fixed. At the above
point, the weak coefficient ratio in the real Hermitian quadrature
basis is about **5.40e8**. Using complex matrix-unit magnitudes gives
4.48. These ratios omit tau, conversion and port hierarchy. The ratio
and the very small slopes limit finite-coupling interpretation.

The manager obtained the tuple by solving the reciprocal determinant
coefficient equations through a finite-dimensional multiplication
pencil. Two physical imaginary swaps split the momentum sums. The
independent auditor reconstructed the exact rational hopping by a
Dirichlet grid recurrence. A Sturm count of the tangent polynomial gives
eight real simple roots and excludes a root at k=π. The derivative divided
by the sum of diagonal cofactors bounds the physical eigenvalue slopes
in the orthonormal code. A second seed was found by continuing physical
eigenvectors and independently certified. These calculations concern
the leading quadratic Hamiltonian. Interacting compact-CFT matching,
dressed momentum and velocity bounds, and unbounded mode growth remain
open. At five flavours, the mass-two tuple in INTERFACE.md has eight simple crossings. Two roots of its degree-ten polynomial lie off the real momentum chart. The certified mass-1.89 tuple has six crossings.

[Literal source tuple](candidate4_initial.json) · [Exact central certificate](audit/certificate_n4_first.json) · [Independent checker](audit/certify.py) · [Alternative certified seed](audit/certificate_n4_second.json)


The one-phase five-flavour tuple μ=.011504769, η=−.068377699,
κL=−.014628901, κR=−.059600754+i·10⁻⁸ gives eight simple crossings
in the second-highest band. Its closest pair-product chord exceeds
.014893478, its smallest normalized physical slope magnitude exceeds
5.204566e−10 and its weak real-generator spread is about 5.96e6. The
two remaining complex Bloch roots have moduli near 9.91e−6 and 100958.
[One-phase input](audit/input_n5_one_chiral.json) · [Exact certificate](audit/certificate_n5_one_chiral.json)

The four-flavour proof also gives a seven-parameter neighbourhood,
with a normalized spectral guard above 1.07772336e−13 at the endpoints
of the eight crossing arcs. At n=5 a complementary fixed-mass exclusion
shows that ten unit roots require a change in the real coefficients
larger than .021963774 in sup norm from the first mass-two centre.
Both imaginary swaps may vary freely in this exclusion.
[Four-flavour robustness](ROBUSTNESS.md) · [Five-flavour exclusion](continuation/trace_exclusion.json)

At n=5 an alternative mass-1.8785271086641 member deletes the entire
RR exchange. Ten Hermitian transitions suffice. Its eight simple
lowest-band crossings have minimum slope above 1.5350318e−9 and
pair-product chord above .00048505669. Its three remaining physical
weak amplitudes have ratio 1.78817, while its four nonzero real
quadratures have ratio 6.78e6. [Deleted-exchange source](audit/input_n5_one_swap.json) · [Certificate](audit/certificate_n5_one_swap.json)
