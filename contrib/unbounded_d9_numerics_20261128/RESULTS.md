# Audited literal finite-coupling results at physical d=9

2026-11-28. **[Numerical; independently implemented AI audit; no human
review, no thermodynamic CFT identification.]**

## Accepted three-cell result

The completed calculation reaches three n=2 cells: **nine physical sites,
84,672 exact even-token states and all 64 physical code states**. It uses
the resolvable parameter table below without changing coefficients between
cell counts. [Final IAS job 17797422](data/m3/accounting.psv) completed
with exit 0:0 in 82 seconds, one CPU and 4 GB. The complete low band is
compared with the full, exact-in-g, second-order-in-lambda Fock operator,
including every interaction. It is not a comparison only of one-particle
levels or free bands.

| Port lambda | Centered full-Fock error against lambda² K2 | Largest eigenpair residual | Auxiliary gap |
|---|---:|---:|---:|
| .1 | 1.90780329e-11 | 9.99e-15 | .73274575 |
| .05 | 1.18960846e-12 | 9.32e-15 | .73249555 |

The error ratio is 16.03724, corresponding to power 4.00335, consistent
with the omitted fourth-order terms. Both matrices have their own vacuum
scalar removed before this comparison; scalar dressing remains in the
raw outputs and is restored in sector-energy comparisons. All physical
code Gram errors are below 3.4e-16. Complex ARPACK's nearly degenerate
vectors were QR-orthonormalized and Rayleigh–Ritz diagonalized before
forming the polar frame. The final Gram error is below 3.3e-13 and the
smallest input-basis singular value exceeds .99973. The earlier unpolished
run is preserved in `data/m3_raw/` and is superseded for these quantities.

The exact and effective ground states both have logical particle number
two. Their particle-addition gaps are about 1.1e-11 at lambda=.1 and
2.7e-12 at .05. Individual smallest adjacent spacings are only 33 and 9
times the measured residual, below our deliberately conservative 100-times
diagnostic floor. The smaller full-matrix error is only 1.28 times that
floor. Thus the data support finite-coupling matching, **not resolved
sub-percent gap corrections, thermodynamic mode counting or a c fit**.
[Full comparison](data/m3/three_cell_comparison.json),
[independent solver convention check](solver/RESULTS.md).

An independently derived finite-sector bound also justifies targeting
this band. For three cells the distinct edge-port supports are disjoint,
so the total unit-port norm is sqrt(2). A rational clock trial and weighted
Gershgorin estimate give charged-cell gap delta*=7329/43670. Min–max
then proves that the **complete 216,000-state selected tiling**, including
odd parity, has exactly 64 low states, all even, separated from the rest
by at least delta*−sqrt(2)|lambda|−6hL, exceeding .0264 and .0971.
This is a proved finite selected-sector statement, independently checked
by the auditor; other tilings are not covered.
[Proof](auditor/THREE_CELL_PARITY.md),
[exact rational/support check](auditor/three_cell_parity_check.json).

## What is computed

The repeated physical d=9 bond is the modified model, with the biased
vacuum clock and actual L1 readout. The exact finite-cluster Hilbert spaces
retain every clock position, all five head species and every payload bit.
Conserved cell-boundary patterns and charged-head parity are the only
sector restrictions. All logical Fock states are retained: 16 for two
n=2 cells and 8 for the tested three n=1 cells. The physical vacuum-clock
code is orthonormal; canonical low-band matrices use its polar overlap
with exact eigenvectors. This code is a comparison frame, not a replacement
for the literal Hamiltonian.

The author and auditor separately assemble the local transition rules,
use different physical basis orderings, derive fourth-order coefficients
by direct resolvents versus wave-operator recursion, and compute polar
frames using Gram square roots versus singular-value decomposition.
They share NumPy/SciPy numerical libraries. Both use dense conserved-charge
blocks in this bounded run, so this is independent assembly/algebra, not
an independent eigensolver-library implementation.

## Parameter tables are distinct

| Quantity | Old coefficient diagnostic | Resolvable ring diagnostic |
|---|---:|---:|
| family n | 2 | 2 |
| q | .21 | .5 |
| w | .4 | .8 |
| D | 2 | 1 |
| Delta | 3 | .5 |
| g | .13 | .1 |
| td | .08 | .01 |
| chi, with hL=lambda² chi | .2 | 2.5e-9 |
| tested lambda | .12, .06, .03 | .1, .05 |
| geometry | two cells with fixed outer R0/L0 | literal periodic L=6 |

Both use phiA=pi/4, phiB=0, psiA=pi, psiB=pi/2 and port phases
exp(-i pi/4), exp(+i pi/4). The ring calculation compares the two lambdas
as separate finite-coupling Hamiltonians. Any size/sector comparison uses
one lambda and exactly the same coefficients on both sides.

The ring point has q>1/4, w>1/2 and Delta!=3. The existing sufficient
ground-sector theorem does not apply. The full-Hamiltonian selector
coefficient used for the same-L comparison is nu_head=1.21238860818403;
fixed-head matrices omit this scalar and restore it before comparing
different head numbers. Team C's separate D=8, lambda=1e-7 point has
different assumptions and a physical velocity near 4e-32; it is used for
coefficient checks, not ordinary-precision full-spectrum diagonalization.

## Literal finite-coupling convergence

[IAS job 17797333](data/finite/accounting.psv) completed with exit 0:0
in 10 seconds on one CPU and 2 GB. All reported comparisons below are in
[comparison.json](data/finite/comparison.json); full matrices, residuals
and exact source snapshots are beside it.

| Comparison | Maximum difference or error |
|---|---:|
| Independent complete K2, open n=2 | 1.05e-17 |
| Independent complete K4, open n=2 | 1.74e-18 |
| Independent complete K2/K4, periodic n=2 | 1.22e-17 |
| Independent open spectra, all 16 levels | 9.86e-15 |
| Independent periodic spectra, all 16 levels | 2.67e-15 |
| Independent wrong-length spectra, all 8 levels | 3.02e-15 |

The periodic fourth-order approximation errors are 3.1060e-9 at
lambda=.1 and 4.8421e-11 at .05, a ratio about 64. After removing the
vacuum scalar from the error, they are 6.3665e-11 and 9.9355e-13.
The open n=2 errors are 2.5678e-9, 4.0234e-11 and 6.2774e-13 at
.12,.06,.03, again consistent with a sixth-order remainder. This is a
finite-cluster convergence check, not a volume-uniform remainder theorem.

The maximum periodic eigenpair residual is 6.46e-15. Its smallest adjacent
level spacings are only 2.19e-13 and 5.42e-14, respectively. These tiny
spacings are not used to fit a central charge or assert resolved bulk
velocities. The auxiliary low-band gap remains above .732.

## Two precise failures of tempting shortcuts

**The old moderate point is not a two-mode band point.** An independent
literal full-Fock g² reconstruction gives reciprocal-root moduli
(.218081, .279846, 3.573395, 4.585452) at zero readout: none is on the
unit circle. Its chi=.2 readout also has no crossings. The old point
validates coefficients and field distortion, not the intended infrared
mode content. This says nothing against the arbitrary-n construction at
its own different parameters.

**A two-cell periodic ring has a large winding correction.** Its two
oriented ports connect the same pair of cells. Their cross term in K2
has vacuum-subtracted operator norm 1.9735769116e-4, much larger than the
approximately 1.66e-7 local hopping scale per lambda² at the proposed
bulk point. Directly summing two open-bond coefficients misses this term.
Its fixed-particle-parity dependence also means a naive full-Fock CAR
decomposition on the periodic ring can report apparent higher-degree
terms from the Jordan-Wigner boundary twist. Ring residuals are therefore
not relabelled as local interactions. The next bulk comparison uses
three cells, where distinct edges create distinct charged-head patterns
at second order.

## Specific full-sector comparisons on six sites

At identical physical L=6, fixed family phases and common nu_head, the
three one-bit-cell even-token sector lies above the intended two
two-bit-cell even-token sector by .0704940096 at lambda=.1 and
.0718208082 at .05. Independent implementations agree on those spectra.
Headless all-R0 has energy zero, above the selected even-sector energy
(-.0566641050 and -.0564786706). Independent follow-up diagonalization
found the selected odd-sector minimum about +.309789 and the wrong-length
odd-sector minimum above +.5195. The complete one-cell length-six sector,
including all charged heads and payloads, has minimum -.0374737768.
Thus all parities of these three specific live-cell tilings are compared.
[Raw finite competitors](data/precision/competitor_grounds.json),
[restored-energy audit](auditor/sector_gaps.json).
These tests do not exhaust all tilings, incompatible sizes or the
thermodynamic limit.

## High-precision interactions and the normal-ordering reference

An independent single-cell spectral construction obtains the full physical
two-cell K2 without a conversion expansion. At 60 and 80 decimal digits,
even the smallest scalar-subtracted higher-Fock remainder agrees to
relative 2.1e-38 or better. The full matrices agree with literal double
assembly within 6.42e-17 at the resolvable point and 8.40e-19 at Team C's
D=8 point. [Precision evidence](data/precision/precision_comparison.json).

At the resolvable point the exact-in-g empty-vacuum quadratic component
has four roots and minimum cell slope 4.73714e-9 per lambda²; its full
local nonquadratic norm is 5.78265e-9 per lambda². This norm is comparable
with the slowest velocity. A projected forward-interaction norm is a
different, smaller quantity and does not include all matching errors.

At Team C's g=.13 point, extracting only the empty-vacuum quadratic part
leaves two roots. This is **not an interacting no-go**: contracting the
retained quartic term in the leading free-sea reference restores four
roots, with pair-sum margin about .0012199863. This is a Wick reorganization
of the same operator and the same microscopic field; no counterterm is
added. The auditor independently integrated the analytic 2x2 occupied
projector and differentiated its Gaussian interaction energy, reproducing
the four roots within 1.13e-12. The complete-K2 higher-degree reorganization
also retains four roots. It is still a reference-Gaussian calculation,
not an interacting self-consistency or infrared theorem.
[Solver results](solver/RESULTS.md),
[independent sea audit](auditor/wick_team_c_audit.json).

## Reproducibility correction to prior source

On IAS mpmath 1.3.0, negative matrix indices do not select the last vertex.
The existing arbitrary-precision `mp_blocks` source therefore omitted the
closing link. We preserved the unchanged source and its failed check,
tested an explicit-index correction, and reproduced **every printed digit
of both historical 70-digit root records**. The authorized source fix
changes only those endpoints and adds an explanatory README note; the
old `checks.json` and analytic proof are unchanged.
[Unchanged/corrected audit](data/m3_raw/compatibility.json),
[rerun of the actual corrected source](data/m3/fixed_roots.json).

## Simplicity and scope

No physical state, term, or phase control is removed. In the previously
stated real Hermitian matrix-unit basis the nonzero support remains
53 basis elements, after reducing the bias and fixing the common positive
scale. For the new ring point, the largest reduced coefficient is
nu_head+Delta+D=2.71238860818403 and the smallest is hL. Their ratio is
about 1.085e11 at lambda=.1 and 4.340e11 at .05. These are microscopic
coefficient ratios, distinct from emergent small velocities. A better
resolved numerical diagnostic has not established a simple or robust
unbounded-c model.

The remaining claims are deliberately finite: a literal implementation,
full-Fock effective matching, an independent audit, and selected finite
sector comparisons. No value of microscopic Virasoro c is extracted.
