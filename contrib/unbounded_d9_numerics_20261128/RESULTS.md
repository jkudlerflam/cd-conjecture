# First independently audited finite-coupling result

2026-11-28. **[Numerical; independently implemented AI audit; no human
review, no thermodynamic CFT identification.]**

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

## One actual sector comparison

At identical physical L=6, fixed family phases and common nu_head, the
three one-bit-cell even-token sector lies above the intended two
two-bit-cell even-token sector by .0704940096 at lambda=.1 and
.0718208082 at .05. Independent implementations agree on those spectra.
Headless all-R0 has energy zero, above the selected even-sector energy
(-.0566641050 and -.0564786706). Omitted parity and one-cell competitors
are being tested separately. These finite comparisons do not exhaust
all cell tilings, incompatible sizes or the thermodynamic limit.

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
