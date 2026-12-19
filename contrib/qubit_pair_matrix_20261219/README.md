# Connected pair and chirality matrices on the two qubit candidates

## Question and status

**[Numerical]** Which physical momentum and
Hermitian quadrature carry the pair signal? This targets the first
question in [the operator matching list](../qubit_ir_cft_team_20261123/TODO.md).
The primary open-chain Hamiltonian, in physical Pauli axes, is
$$
 H=\sum_j [19 X_j Y_{j+1}/32+13Y_j X_{j+1}/32+Z_jZ_{j+1}]
                           -1.783\sum_j Z_j .
$$
The phase-1.53 chain is a **separate** comparison at its own
couplings in [the simulation record](../typhon_d2_c2_reproduction_20261211/README.md).
Both are nearest-neighbour, one-site translation-invariant bulk
Hamiltonians at physical $d=2$. Boundary conditions are open,
with a whole onsite field at both ends.

Use the previously optimized IAS states from that contribution,
without updating them. The [survey](survey.py) reads only the
records named by the plans. Job 18107048, run
`cd-pair-inventory-20261219a`, completed in four seconds
with exit 0. The finished tags include both four-term parities
at lengths 128 and 256 and the lower-energy phase-1.53 sectors
at both sizes. Use the lower energy at each length, even at
128 and odd at 256. Keep the opposite four-term sector at
256 as a boundary-sensitivity check. These are finite states
at bond dimensions 1024 and 1536 respectively. No conclusion
about an asymptotic Virasoro charge or a locking dimension
follows from these checks alone.

All five contractions are complete. [The matched fits](FITS.md#256-sites-odd-four-term-sector) compare the parity sectors.
The [frequency table](peaks.txt) is reproduced from the released
matrices by running `python3 peaks.py data matrix` in this folder.

## Measurements

Write $b=(X+iY)/2$, $P_d(j)=b_jb_{j+d}$,
$R_2(j)=b_j b_{j+2}^\dagger$, $n=b^\dagger b$.
In the original axes of each bond, use probes
$O=(P_2,P_3,R_2,n,b)$. For distant nonoverlapping pairs save
the full matrices
$$
 C_{ab}=\langle O_a(i)^\dagger O_b(j)\rangle_c,\qquad
 A_{ab}=\langle O_a(i)O_b(j)\rangle_c,
$$
including the subtraction of measured one-point functions.
The files use zero-based sites, start positions of the probes,
and right sites $j=i+4,\ldots,L-4$. Outside that range the
storage zeros are unused. Left anchors are $L/8+(0,1)$,
$L/4+(0,1,2,3)$ and $3L/8+(0,1)$. A right environment for
each probe can be shared over all anchors. Independent dense
vectors test every channel including the cross-separation phases.
The production code checks the archived entropy profile, density
correlations, pair means, normal and anomalous same-separation
rows and one-body functions. It refuses incomplete checkpoints.

For quadratures $X_a'=O_a+O_a^\dagger$,
$Y_a'=-i(O_a-O_a^\dagger)$ the connected blocks in $XX,XY,YX,YY$
order are $2\operatorname{Re}(C+A),2\operatorname{Im}(C+A),
2\operatorname{Im}(A-C),2\operatorname{Re}(C-A)$.
In particular the physical four-term chain's range-two
chirality is $-2Y'_{R_2}$ and its range-two $XX-YY$ bond
is $2X'_{P_2}$. The [symmetry table](../qubit_ir_cft_team_20261123/theory/THEORY.md)
permits different quadratures of the same staggered field in
these two observables.

## Analysis plan

* Compare the free momentum and the predetermined physical
  $\pi$ for the normal pair rows. Retain the complex functions
  and both signs of momentum. Separate the two distances and
  the windows $0.10L$ to $0.30L$ and $0.15L$ to $0.38L$.
* Compare staggered correlations of the separate quadratures,
  their cross terms, the chirality and the one-body peaks.
  Use the four adjacent quarter-chain anchors as the primary
  average. Check the two alternate sets separately. Report
  disagreements instead of pooling different parity sectors
  or the two Hamiltonians.
* Changes with the window, sector and anchor are systematic
  sensitivities. A finite-window maximum or a fit to a power
  law does not prove the corresponding primary assignment.

## Reproduction

Codex (GPT-6), 2026-12-19. New read-only contractions and
analysis using the existing [independent solver](../typhon_d2_c2_reproduction_20261211/z2mps.py).
Run `python3 test.py` in this folder with NumPy and SciPy
for the dense check (about one second, maximum absolute
errors below $9\,10^{-16}$ in both parities). The
[measurement driver](measure.py) reads only the specified
completed project tag, records the tensor and metadata hashes
and writes the compact observables in the job's results directory.
Use the [Typhon driver](../../tools/typhon/README.md) from the
repository root with a fresh name and one of this folder's
job recipes. The optimized states must be present on IAS to
repeat that step. No independent human review.

## Compact measured data and first cross-check

**[Numerical]** The [data directory](data) contains only the measured
observables, with tensor and record hashes in each file's JSON
metadata. The [validation and amplitude script](blocks.py) checks
their format and exact parity zeros. Run it with Python 3.10+ and
NumPy/SciPy in this directory, optionally passing the fetched
survey results directory as in [the frequency analysis](FREQUENCIES.md).
That option also checks the hashes of the original records, the
checkpoint sizes and the saved rows. Each table uses both windows in
order for Q (quarter, four anchors), E (eighth, two anchors) and
T (three eighths, two anchors). Form an ordinary mean of the connected
matrix over anchors at fixed $r$ and then an ordinary mean weighted by
$(-1)^r$ over the window, without symmetrizing the two ends.

| Recipe | IAS allocation | State | Elapsed | Max entropy error | Max old row or mean error |
|---|---:|---|---:|---:|---:|
| [four128](four128.job.json) | 18107050 | completed 0:0 | 4m49s | $1.71\,10^{-14}$ | $1.48\,10^{-14}$ |
| [four256](four256.job.json) | 18107051 | completed 0:0 | 27m24s | $2.69\,10^{-14}$ | $2.30\,10^{-14}$ |
| [four256p0](four256p0.job.json) | 18107055 | completed 0:0 | 16m59s | $2.61\,10^{-14}$ | $1.94\,10^{-14}$ |
| [p153c128](p153c128.job.json) | 18107052 | completed 0:0 | 4m16s | $1.12\,10^{-14}$ | $5.10\,10^{-15}$ |
| [p153c256](p153c256.job.json) | 18107054 | completed 0:0 | 16m49s | $1.60\,10^{-14}$ | $5.89\,10^{-15}$ |

Run names use the recipe stem between `cd-pair-` and `-20261219a`.
In the four-term 128-site even state, the largest forbidden
cross correlation of a chirality-block observable with either
$X'_{P_2},Y'_{P_3},X'_{R_2}$ or $2n$ is below $8\,10^{-10}$
over every recorded row, including short distances and both
orders. For phase 1.53 the same maximum exceeds $0.008$.
There is no reason to impose those blocks on the latter state.

For the four-term case the two diagonal blocks use the order
$K=(Y'_{P_2},X'_{P_3},Y'_{R_2})$ and $B=(X'_{P_2},Y'_{P_3})$.
The first two columns after the row name are each block's ratio
of second to first singular value. The next six compare replacing
the first probe of that block by each subsequent one at the right
(r) or left (l) end, leaving its other end unchanged and dividing
by the first diagonal element. For example YRr is
$M_{Y'_{P_2},Y'_{R_2}}/M_{Y'_{P_2},Y'_{P_2}}$.
The physical chirality ratio has an extra factor $-2$.

At 128 sites $K$ gives a singular value ratio of $0.00080$ to
$0.00221$ across all six averages. The right replacement ratios
are $1.107$–$1.124$ for $X'_{P_3}$ and $0.538$–$0.542$ for
$Y'_{R_2}$.
The left ratios are more sensitive to the anchor, especially
for $X'_{P_3}$. The $B$ block has singular value ratios up to
$0.0313$. Several raw rows in it visibly oscillate.
These low ranks apply to window sums. They cannot distinguish
one common field from unresolved or proportionally coupled fields.
