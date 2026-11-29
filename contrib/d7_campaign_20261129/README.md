# Five leading modes at physical d=7

November 29, 2026. The original seven-state Hermitian nearest-neighbour
bond has five pairs of simple Fermi points at six payload bits per cell.
Adding one diagonal bond projector gives five pairs with five payload
bits. Both have exact certificates that separate all 55 unordered
momentum pair sums, including doubles. A separate construction proves
two nonresonant leading modes at every size n≥3. A diverging number of
modes and an interacting microscopic compact CFT remain open at d=7.

Here n counts the payload bits in a selected cell of n+1 physical sites.
Every entry uses the same microscopic dimension and one-site translation
invariance. The leading energy unit for these finite examples is
$\tau=\lambda^2g^2 |v_0v_n|^2$, with neutral clock endpoint amplitudes
$v_0,v_n$. Slopes use cell momentum. Multiplication by $(n+1)\tau$ gives
the corresponding physical velocity in site units. A pair margin is a
chord distance between the nearest two pair products on the unit circle.

| Seven-state bond | n | Simple Fermi points | Lower bound on pair margin | Lower bound on slowest slope in $\tau$ | Reproducible evidence |
|---|---:|---:|---:|---:|---|
| Original, balanced weak coefficients | 3 | 6 | 0.04108 | 1.071e-5 | [Physical control audit](../d7_simple_coefficients_20261129/audit/README.md) |
| Original, first mass-two point | 4 | 8 | 0.01911 | 7.164e-11 | [Exact certificate](../d7_larger_n_20261129/audit/certificate_n4_first.json) |
| Original, one imaginary swap quadrature | 5 | 8 | 0.01489 | 5.204e-10 | [Exact certificate](../d7_larger_n_20261129/audit/certificate_n5_one_chiral.json) |
| Original, one imaginary swap quadrature | 6 | 10 | 0.00063478 | 1.3166e-16 | [Exact certificate](../d7_larger_n_20261129/audit/certificate_n6_chiral.json) |
| Original, coordinated phases on both swaps | 6 | 10 | 0.00817899 | 7.6479e-17 | [Exact certificate](../d7_larger_n_20261129/audit/certificate_n6_balanced.json) |
| One additional projector onto the two-site state W R1, carrier mass 1.89 | 5 | 10 | 0.00024271 | 1.6290e-11 | [Exact certificate](../d7_clock_variants_20261129/n5/audit/certificate_rounded.json) |

The earlier seven-state work had two- and three-mode members. The
four-flavour certificate has eight real roots. At the five-flavour point
on the original bond, the other two roots of the degree-ten tangent
polynomial are nonreal. Likewise, the six-flavour original member has
two nonreal roots left. The added diagonal projector has a direct
physical meaning. It detects a W head followed by an occupied right bit,
so it adds the onsite profile $|v_j|^2$ with a single coefficient. That
additional freedom lets the five-flavour determinant acquire a fifth
pair. The fastest certified member found with this projector uses carrier
mass 1.89. A separate mass-two member has a larger pair margin, above
0.00111, with physical controls specified to twelve decimal places.
The coordinator reproduced the certificates in the table and this
twelve-decimal member from their inputs.
[Projector and sensitivity to physical coefficients](../d7_clock_variants_20261129/n5/conditioning/README.md) ·
[Starting results](../unbounded_c_campaign_20261128/FIRST_RESULTS.md)

## The arbitrary-size argument

At every fixed n≥3 there is also an analytic parameter schedule with
exactly four simple Fermi points and all ten pair sums distinct. Two
physical fields cancel the zeroth and first Fourier coefficients of the
determinant, leaving a dominant second harmonic. Both Fermi pockets are
in a single band. For each fixed n at sufficiently large carrier mass,
bounded normalized controls with the swap vector bounded away from zero
yield at most four Fermi points. This identifies a regime in which the
two-mode construction is already optimal.
[Arbitrary-size proof](../d7_all_n_20261129/flow/README.md) and
[precise upper-bound hypotheses](../d7_all_n_20261129/audit/HIGH_MASS_CAP.md)

Moving the cut near the middle gives the two physical swap magnitudes
a ratio $1+O(1/n)$. For every n divisible by four the ratio can be
exactly one. Two fields place the reciprocal roots at prescribed
angles, and changing the phase of one existing swap separates the
ten pair sums while preserving both magnitudes. The parameters can be
chosen separately at each n so that the smallest pair-product chord
exceeds 1/25 along the entire sequence. The slow velocities and the
permitted coefficient errors can still shrink with n.
[Balanced-swap proof and uniform angular margin](../d7_all_n_20261129/BALANCED.md)

The [sector comparison](NONZERO_PORT.md) adapts a finite-ring variational
argument to the seven-state bond with both complex swaps. It concerns which
physical cell pattern minimizes energy. The number of Fermi points and
the interacting Virasoro central charge require additional arguments.

The [pair-product criterion](NONRESONANCE.md) gives exact nonresonance
witnesses for every size from two through twenty at mass two. Any open
region with simple Fermi points at one of these sizes contains points
with separated momentum pairs. A single complex physical swap suffices
as the interpolation target. Locating an increasing number of unit-circle
roots is the remaining leading-band question.

There is now a direct test for increasing the mode count. At two distinct
six-flavour masses, the fifth Fourier harmonic of the band determinant
dominates both the other harmonics and their derivatives strongly enough
to certify ten simple crossings. The same inequality works at any
harmonic index. At n=7, a dominant sixth harmonic would give twelve
crossings. Proving that the dominant index grows on a sequence would
settle the leading-band question. The large-mass cap above explains
why an extension must leave at least one of its hypotheses.
[General criterion and six-flavour witnesses](../d7_all_n_20261129/HARMONICS.md)

Directly carrying the two certified chiral n=6 inputs at masses 2.03658
and 2.56653 into an n=7 cell gives **zero** Fermi points in each case.
This pilot holds the carrier mass and the six normalized weak controls
fixed, while recomputing the physical hopping and clock at the new cell
length. The eight-vertex clock has weights
$[2-2\cos(2\pi j/9)]/18$ for $j=1,\ldots,8$. Enclosing
$2\cos(2\pi/9)$ via $x^3-3x+1=0$ and bounding each Fourier coefficient
gives $2\sum_{r\ge1}|d_r|/|d_0|<0.03979$ and $<0.000990$, respectively.
The determinant therefore has fixed sign at every momentum. Both bounds
reproduced with 192 and 256 bits. A twelve-crossing n=7 member would
require different normalized controls or mass from these two inputs.
[Exact verifier](seven_bit_transfer.py) · [Inputs and bounds](seven_bit_transfer.json)

## Simplicity and finite conversion

At three flavours, physical backgrounds with comparable real coefficients
and backgrounds with fewer matrix units are both available. One audited
point has a largest-to-smallest weak real coefficient ratio of 1.64853.
A second ties both swap phases. In units of $U=\lambda^2g^2/24929$ the
data fields are $(-47,84)$ and the swaps are $(-60,98)(1-i)$. Its weak
real coefficient ratio is $98/47$. A field-free point uses just two
swaps, with weak real ratio 5000 and a larger minimum slope. The full
bond includes the walk, the active-head cost, the conversion, the port
and the common weak scale. The certificates include simultaneous
perturbation boxes for the mass and the individual weak coefficients.
[Audited seeds](../d7_simple_coefficients_20261129/audit/README.md) and
[term counts and full coefficient spreads](../d7_simple_coefficients_20261129/physical/README.md)

On the six-flavour bond, using both existing exchange phases reduces the
ratio of weak real coefficients from 7.57e12 to 7.95e10 and increases the
pair margin from 0.000635 to 0.00818. Another point reduces the ratio to
6.76e10 and gives a smaller momentum margin. Setting both phases to zero
gives ten simple roots at a weak ratio of 18.27. The five pairs
$(+k_i,-k_i)$ then all have zero total momentum. A literal two-particle
calculation and an independent interval calculation find **all ten**
off-diagonal pair transfers nonzero at order $\lambda^2g^4$. Their
magnitudes in units of $g^2\tau$ are between 1.72e-5 and 1.63e-4.
The infrared flow of these interactions remains open.
[Phase and hierarchy comparison](../d7_larger_n_20261129/PHASE_HIERARCHY.md) ·
[Signed pair-transfer matrix](../d7_microscopic_checks_20261129/COOPER_N6.md)

At n=3 the tied-phase integer member retains six simple crossings in the
vacuum-normal-ordered quadratic Hamiltonian at $g=1/512$, with conversion
treated exactly to second order in the port. The pair chord exceeds
0.04168 there. The full coefficient ratio is about 2.62e12 at
$\lambda=1/128$. At $g=1/32$ the quadratic part has zero crossings for
each of the four three-flavour members tested.
[Finite-conversion certificates and physical perturbation boxes](../d7_simple_coefficients_20261129/constraints/CONTINUATION.md)

The Typhon study compares the vacuum-normal-ordered quadratic part at
second order in the port with conversion retained to all orders. For
the first four-flavour point it gives eight roots at g=1e-6 and 1e-5.
At g=1e-4 the fixed fields give zero. Adding the common density
correction $g^2/100$ in the normalized field restores eight. The local
nonquadratic norm is about 23.2 times the slowest one-body slope at that
retuned point. A restored crossing count alone gives limited evidence
about interacting criticality. All 256 two-cell payload states enter
the local interaction test. [Microscopic evidence](../d7_microscopic_checks_20261129/INTERFACE.md)

## Research and verification

| Continuing team | Completed follow-up |
|---|---|
| A, larger cells | Certified four pairs at n=4 and n=5 and five at n=6. Reduced the weak coefficient ratio by coordinating two exchange phases. [Results](../d7_larger_n_20261129/SHARED_SUMMARY.md) |
| B, arbitrary cell length | Proved two modes at every n≥3 with uniform angular separation. Checked a Fourier criterion for more modes at two masses. [Results](../d7_all_n_20261129/SHARED_SUMMARY.md) |
| C, alternative clock | Added one physical two-site projector to obtain five modes at n=5. Quantified sensitivity for four certified parameter choices. [Results](../d7_clock_variants_20261129/SHARED_SUMMARY.md) |
| D, microscopic checks | Tested finite-conversion corrections, retuned the n=4 density, and bounded every resonant pair transfer at the real n=6 point. [Results](../d7_microscopic_checks_20261129/SHARED_SUMMARY.md) |
| E, simpler coefficients | Certified three-mode seeds with tied phases, balanced weak coefficients, or fewer fields, and tested the quadratic crossings at finite conversion. [Results](../d7_simple_coefficients_20261129/SHARED_SUMMARY.md) |

The five existing chats accepted explicit GPT-6.2 Astra, Max reasoning
overrides for this round. Each launched two fresh researchers and a
dedicated auditor with the same explicit settings, fifteen workers in
total. The coordinator verified the successful dispatches and all five
worker launch records. The [chat identifiers](../unbounded_c_campaign_20261128/REGISTRY.json)
are stable across rounds. The new launch records are in
[A](../d7_larger_n_20261129/PROGRESS.md),
[B](../d7_all_n_20261129/PROGRESS.md),
[C](../d7_clock_variants_20261129/PROGRESS.md),
[D](../d7_microscopic_checks_20261129/PROGRESS.md) and
[E](../d7_simple_coefficients_20261129/PROGRESS.md).
All five chats finished their assignments and pushed their results.
All 25 submitted one-CPU Typhon jobs completed with exit code 0:0.
Team A ran eight, C ran three, D ran eleven, and E ran three.
Team B ran its checks locally.
