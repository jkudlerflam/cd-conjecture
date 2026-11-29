# Seven-state Hamiltonians with growing numbers of critical modes

November 29, 2026. This is the second round of the five-chat investigation.
The starting point is a literal, one-site translation-invariant Hermitian
nearest-neighbour bond on seven states. At the start of this round its
two- and three-flavour leading symbols had independent finite certificates.
At three flavours the ratio among nonzero **weak** coefficients in the
displayed real Hermitian basis was about 28,965. The physical coupling
needed to turn on these backgrounds supplies a further scale.
[Starting results](../unbounded_c_campaign_20261128/FIRST_RESULTS.md)

| Continuing team | Question and acceptance check |
|---|---|
| A, larger cells | Can the original physical controls give more than three pairs of Fermi points? Construct a larger seed and check its determinant, control membership, simple roots, velocities and momentum resonances. |
| B, arbitrary cell length | Can the number of crossings be shown to diverge along a sequence of cell sizes? Derive a structural bound or an explicit asymptotic construction for the actual carrier resolvent. |
| C, alternative clock | Can a different local clock or readout on the same seven states give a tractable limiting symbol? Write the physical bond and track its active carriers and onsite terms. |
| D, microscopic checks | How closely do the physical matrix elements and finite-coupling corrections match the proposed symbols? Rebuild the projection independently and validate the highest credible seed. |
| E, simpler coefficients | How many independent controls, transition terms and small real quadratures can be removed? Look for coarse coefficients and verify a region of stability in physical parameters. |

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

At four flavours the first independently certified mass-two point has
eight simple unit-circle roots and all 36 pair products separated by
chord distance above 0.01911280. The smallest leading slope is just above
7.16e-11 in the weak energy unit per unit of cell momentum. The physical
Hamiltonian keeps its seven states and the two fields and LL/RR swaps.
[Larger-size certificate](../d7_larger_n_20261129/audit/certificate_n4_first.json)

At five flavours an exact certificate gives eight simple Fermi points,
with the other two roots of the degree-ten tangent polynomial nonreal.
The smallest slope is above 7.33e-10 in its leading unit and the 36 pair
products have minimum chord above 0.01006. This extends the cell size at
the four-mode count. [Five-flavour certificate](../d7_larger_n_20261129/audit/certificate_n5_eight.json)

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

At three flavours, physical backgrounds with comparable real coefficients
and backgrounds with fewer matrix units are both available. One audited
point has a largest-to-smallest weak real coefficient ratio of 1.64853.
A second ties both swap phases: in units of $U=\lambda^2g^2/24929$ the
data fields are $(-47,84)$ and the swaps are $(-60,98)(1-i)$. Its weak
real coefficient ratio is $98/47$. A field-free point uses just two
swaps, with weak real ratio 5000 and a larger minimum slope. The full
bond includes the walk, the active-head cost, the conversion, the port
and the common weak scale. The certificates include simultaneous
perturbation boxes for the mass and the individual weak coefficients.
[Audited seeds](../d7_simple_coefficients_20261129/audit/README.md) and
[term counts and full coefficient spreads](../d7_simple_coefficients_20261129/physical/README.md)
