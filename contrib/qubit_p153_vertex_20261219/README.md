# Energy and flux vertices on the phase-1.53 qubit

**[Measurement protocol and numerical dense checks.]**
Use the nearest-neighbour Hermitian translation-invariant
bulk bond of [the independent phase-1.53 calculation](../typhon_d2_c2_reproduction_20261211/README.md)
at microscopic $d=2$,
$$
 h_j=\frac{1+\operatorname{Re} w}2 XX+
       \frac{-1+\operatorname{Re} w}2 YY+
       \frac{\operatorname{Im} w}2 (XY-YX)+10ZZ
             -\frac{19.97589125}{2}(ZI+IZ),\qquad
                        w=e^{1.53i}/80 .
$$
Use whole fields at the open ends. There are six
nonconstant Pauli monomials per translate after collecting
the fields. The displayed one-parameter phase variation
at fixed other coefficients is distinct from the more
general four controls of pairing, complex hopping and
field after fixing the $ZZ$ scale. In the stated
Pauli basis the ratio of largest to smallest nonzero
magnitudes is $19.97589125\times160/\sin(1.53)$, about
3,199. There is also a cancellation in the sum of
the $XX$ and $YY$ coefficients.

Can the smooth direct and reflected current correlations
and both energy vertices be described by the same two
sound modes on the measured scales? This is a separate
test from the [four-term strip](../qubit_energy_vertex_20261219/README.md).
Neither its antiunitary block zeros nor its fitted speeds
are imposed here. A fit alone would not identify the
infrared Virasoro central charge.

## Predeclared measurements

Keep the previously measured [states](../qubit_pair_matrix_20261219/README.md)
at length 128 even and 256 odd, with no optimization.
Use the same site-centred probes $n,D_1,K_1,D_2$ and
[three endpoint filters](../qubit_energy_vertex_20261219/vertex.py)
as for the four-term vertex. The left centres are
$L/8,3L/16,L/4$ in zero-based indices. Reflect those
filters at the right. The six convolutions of the
normalized box have input widths 5 and 9 respectively.
Retain the full $12\times12$ arrays, without averaging
the two directions. For each possible centre $j$ with
three-site support disjoint from the endpoint filters
record the connected third cumulant with each of

* $(h_{j-1}+h_j)/2$, $i[h_{j-1},h_j]$ and $h_j-h_{j-1}$,
* the same four currents,
* $(XIX-YIY)/2$ and $(XIY+YIX)/2$ on the three sites.

Keep the corresponding means, two-point functions with
each endpoint and the common endpoint pair matrix.
The outer $n$ omits its identity term, while central
$n$ includes it. Energy has vacuum diagonal subtracted,
which leaves the cumulant unchanged. The [driver](detuned.py)
uses $I,n,X,Y$ on each middle site and shares all
transfers for the nine observables. The filters and
all data are in physical site units. Check Schmidt
entropies against the checkpoint, norm, Hermiticity,
vanishing centered means and invariance of the endpoint
correlator under moving the contraction cut.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 dense_test.py`
with NumPy and SciPy here in about two seconds.
The [state-vector comparison](dense_test.py) uses
random complex 14-site MPS in both parities, direct
Pauli actions, a file round trip and interrupted/restarted
contractions with different block sizes. The [largest
absolute error](dense_test.txt) is below $9\times10^{-15}$
over 2,996 entries per parity. The read-only IAS
recipes [128](p128.job.json) and [256](p256.job.json)
use the archived tags and require the original IAS
checkpoints. Use the [Typhon wrapper](../../tools/typhon/README.md)
with a fresh run name for each. Only observable tables
and metadata are written to the result directory.

The first 256-site allocation 18111587 exhausted its
40 GB memory limit after 2:00:03 (Slurm exit 0:125).
The [retry recipe](p256b.job.json) caches the left
environments at the start of each eight-site block,
then reconstructs one block at a time on the reverse
sweep. At 74 centres this takes ten block starts and
at most seven additional cached positions. The retry
also allows 64 GB. After each block an atomic NPZ
checkpoint retains the finished suffix, without any
MPS tensors. To resume, append the path of that
checkpoint to the command in a fresh recipe, including
it in the files list if staged locally. The reader
checks the state and record hashes, filters, observables,
sites and endpoint means, then replays only identity
transfers through the saved suffix. A different source
is rejected in the dense test.

Codex GPT-6, 2026-12-19. No independent review.
The [strip identities and necessary rank tests](FOLDED.md)
allow different left and right speeds and independent
overlaps on all four probes. The geometry and discrepancy
metrics are fixed before reading the vertex tables.
A [sharp common-subspace bound](SUPPORT.md) allows
a general two-by-two matrix at every geometry. On
the separate four-term qubit it requires at least
27.7% correction on the full 256-site raw arrays.
The [two-pair fits](FOUR.md) attain 2.07% raw joint
error in both 256-site parities of the four-term qubit.
Transferring the parameters between parities costs
about 3.2%, with larger deviations across lengths.
A [quartic certificate](COMMON.md) excludes a single
common reciprocal speed below 15.95% raw error on the
four-term 256-site data, for any number of pairs.
For arbitrary multiplicity the [endpoint theorem](ENDPOINTS.md)
reduces an entire reciprocal speed interval to two
positive matrices, including the mixed flux channel.
The [one-sided constraints](THRESHOLD.md) force visible
speeds below .088 and above .268 at 5% raw error in
both 256-site four-term states. These are conditional
finite-strip statements with no multiplicity cap.
The [joint ratio bounds](SPREAD.md) locate the smallest
admissible speed ratio to within .02. At 5% raw error
the two 256-site states require ratios above 4.34
and 4.22 respectively.
The [channel holdouts](HOLDOUT.md) test what the
other two observables predict. Both energy and flux
are better predicted than covariance. The latter
uses a noise-sensitive inverse on the slow support.
## Phase-1.53 table audit

Run `OPENBLAS_NUM_THREADS=1 python3 audit.py` here with
NumPy and SciPy in a second for the [synthetic tests](audit.txt).
The [checker](audit.py) compares density, distance-two
chirality and pairing means with the original pair
measurement. With $b=(X+iY)/2$, the two real pair probes
are twice the real and imaginary parts of $b_{j-1}b_{j+1}$.
The chirality is minus twice the imaginary part of
$b_{j-1}b^\dagger_{j+1}$. Add back the half constant
for density only at the middle. For every measured
mean, endpoint pair and third cumulant, adding half
the bond difference to the energy recovers the same
quantity as subtracting it at the next site. Both
tests pass within $1.5\times10^{-14}$ absolute error
on random 24-site states in the two parities.

The driver keeps all disjoint middle sites. There are
34 at size 128 and 74 at size 256. The three central
filters use 34 and 66, respectively. The [reader](folded.py)
locates filter support by site coordinate so the four
unused positions on either side at 256 receive zero
weight. Independent direct summation tests both lengths.
Pass a length and optional data directory to the checker
to inspect the table, the source and record hashes, and
the combined reflection and conjugation discrepancies.
With [independent branch speeds](TILT.md) and any
multiplicity, covariance and energy already force a
greater than threefold speed spread at 5% raw budget
on the four-term states.
With separate channel budgets, [one pair](MINIMAX.md)
needs at least 33.45% in some channel at 256 sites.
Covariance and energy still require over 15.48%
without the flux identification on those states.
At [128 sites and phase 1.53](PHASE128.md), the
filtered flux fails the reflection test by 37.97%
in relative distance. The better two-channel
covariance and energy fit cannot predict that flux.
At [256 sites in odd parity](PHASE256.md), flux needs
a 50.51% correction. The full three-channel distance
remains above 29.18% with unrestricted speeds and
arbitrary multiplicity.
On [covariance and energy alone](TWO128.md) an
unequal-speed two-pair fit improves on the global
reciprocal optimum even with unrestricted multiplicity.
This is a post hoc diagnostic on the same 128-site state.
The [uncapped inverse problem](ESCAPE.md) has a
discontinuity at reciprocal propagation. At any
positive asymmetry allowance, arbitrary fast weakly
coupled pairs can supply the entire reflection-allowed
flux span on both measurement grids.
The [continuous inverse problem](ALL.md) bounds the
best fits at **all** speed ratios with no multiplicity
cap. Its three-channel raw minima at 256 sites are
about 1.16% and 1.10% on the four-term states.
The [shorter covariances](ARMS.md) and
[local Gaussian test](WICK.md) give further checks
at phase 1.53, the latter allowing boundary conversion.
On the separate four-term qubit, a [local transport fit](WAVE.md)
exists at 0.5% error in each 256-site parity, with
four separated signed speeds under the stated
four-probe hypothesis. A [common speed](COMMON_WAVE.md)
needs at least 2.93% on the same first derivatives
and 28.60% when also enforcing second derivatives.
The [wave-equation test](WAVE_CONE.md) for the latter
allows any number of propagating components.
The [five-array minimax certificate](TRANSPORT.md)
finds two-speed transport at 0.912% correction for
each 256-site state. A shared transport matrix across
both parities requires 1.238% to the displayed precision.
A [simultaneous local fit](PARITIES.md) of the derivative
arrays, energy and flux in both 256-site parities needs
2.94738% relative correction with the measured middle
covariances fixed. The [residuals with separate current
bases](SEVEN.md) are slightly smaller.
