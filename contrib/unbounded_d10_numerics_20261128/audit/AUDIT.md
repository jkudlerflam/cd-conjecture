# Independent audit of the original mobile response

2026-11-28. Dedicated auditor `/root/response_auditor`, requested model
`gpt-6-astra`, reasoning `max`. The manager records the actual deployment
IDs. This is independent agent review, not human review. The auditor made
no Git mutations or cluster submissions and ran no large local many-body
calculation. All assertions below concern the **original** corrected d=10
model, never the modified nine-state clock/readout.

**[Checked]** The tiny bath implementation and normalization, the compact
large-basis operator, the fetched N=10/N=12/N=14 calculations, the balanced
source identity, and the static and finite-J source certificates pass the
independent checks described below. The finite-J bound is a theorem about
the defined second-cumulant expression. It is not a microscopic sector
selection theorem at the physical interpolation coupling.

## 1. Decisive independent bath and clock calculation

[`independent_checks.py`](independent_checks.py) imports no project code.
It enumerates ordered boson coordinates, converts each to gap occupancies,
builds every phase-model hop directly with amplitude -1, and diagonalizes
the complete N=4 and N=6 bath. It constructs the full spectral resolvent,
then independently evaluates the complete Bethe contact determinant sum.
Selected determinant eigenvectors are also checked directly against the
Hamiltonian and their claimed normalization. The largest bath has 462
states; the largest finite-J clock/bath matrix has 4,158 states.

The complete spectral and determinant responses agree within `3.9e-16`.
Determinant eigenvector residuals are below `4.4e-15`. Constant, local,
and normalized cosine source finite differences check the factors of
two and N: the u-squared coefficient for the uniform contact sum is
`-N gamma(0)`, for one contact it is `-T_N`, and for the normalized
nonzero cosine it is `-gamma(2pi/N)`.

| N=V | gamma(0) | gamma(2pi/N) | T_N | M_N |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 0.0245369046313379 | 0.0962741636227086 | 0.0774768756846454 | 0.1890964344845351 |
| 6 | 0.0249725351515281 | 0.0997766983316022 | 0.0848338254286613 | 0.1910746867087860 |

At N=6,q=pi, Bethe sets differing in more than two integers contribute
`0.000450093721277423` to gamma. The same-grid two-particle-hole truncation
therefore fails at nonzero q, independently reproduced here. Its canonical
q=0 validity supplies no all-q truncation. The hydrodynamic q-to-zero
prediction remains distinct from the canonical zero mode; these checks
do not prove the hydrodynamic limiting formula or a uniform response bound.

The independent clock construction retains both endpoint chemical-potential
halves and all actual contact weights. At N=V=6, fixed original nu_10, it
compares the exact eta=1 energies for `(3,3)` and `(2,4)` with the defined
finite-J second cumulant, using denominators `omega+J alpha delta`.

| J/t | Exact energy difference | Second-cumulant difference | Exact minus cumulant |
| ---: | ---: | ---: | ---: |
| .025 | .0015346276793240 | .0015345951336085 | 3.25457e-8 |
| .05 | .0030598132350841 | .0030595607532540 | 2.52482e-7 |
| .1 | .0060819462237030 | .0060800421131768 | 1.90411e-6 |
| .2 | .0120131569763595 | .0119994777030401 | 1.36793e-5 |

All exact eigenvector residuals are below `3.3e-13`. Symmetric small-eta
differences at J/t=.2 reproduce the second coefficient within `1.9e-9`.
The nonzero eta=1 discrepancies explicitly demonstrate that the second
cumulant is not the complete microscopic answer. These are two small
non-target words, not a balanced b=10 defect or a thermodynamic comparison.

## 2. Compact builder and IAS artifact verification

[`compact_builder_audit.py`](compact_builder_audit.py) compares the
researcher's compact separator representation with the independent
boson-coordinate operator under an explicit basis permutation. Nine cases
include N=4,6 at half occupancy, unequal N,V, one vacancy, and the doubled
periodic bond for N=2. Every matrix entry and every contact projector agree
exactly. The positive complementary-Vandermonde ground state differs from
the dense eigenvector by at most `2.6e-15`, and the compact-CG responses
differ from the independent complete spectral responses by at most
`3.3e-15`. The source SHA recorded in the audit equals the IAS source SHA.

[`ias_result_audit.py`](ias_result_audit.py) is a separate standard-library
artifact verifier. It reads the fetched source/configuration archive,
recomputes all three SHA-256 checks, checks allocation and completed exit
status, checks the exact dimension/nonzero count, reconstructs gamma from
G by a separate scalar DFT, and recomputes the canonical q=0 fermion sum.
No large calculation is rerun locally.

| N=V | Gap states | gamma(0) | gamma(2pi/N) | T_N | True relative CG residual |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 10 | 92,378 | .0251940228629384 | .1022094517400196 | .0905947049368222 | 7.29e-13 |
| 12 | 1,352,078 | .0252319884164401 | .1026892984221119 | .0920060129431504 | 7.37e-13 |
| 14 | 20,058,300 | .0252548660644192 | .1029901564652441 | .0930051516541516 | 8.51e-13 |

All three jobs completed with exit `0:0`; stderr is empty. The initial
N=10,12 jobs each used one allocated CPU and 2 GB. Their peak reported RSS
was about 109 MB and 626 MB, and solver times were .60 s and 6.69 s.
After that checkpoint was published, the coordinator explicitly requested
a measured N=14 continuation. Its one-CPU, 24 GB, ten-minute allocation
was justified by the N=12 measurements and a conservative temporary-storage
estimate. It completed in 245.88 solver seconds with 9,033,125,888 bytes
peak RSS. The archived solver SHA is unchanged across all three jobs.
Tightening the CG tolerance from `1e-9` to `1e-12`
changed any gamma by at most `3.49e-11`. The independent canonical sums
agree within `1.65e-14`; the analytic-ground residuals are below `1.01e-14`.
Full provenance hashes and result diagnostics are retained in
[`ias_result_audit.json`](ias_result_audit.json).

The finite-volume gap bound suggested by the compute researcher also
passes analytic review. For even N=V, L=2N, a principal material momentum
q corresponds to an antiperiodic free-fermion grid shifted by q/L. Its
unconstrained lowest energy is `E0 cos(q/L)` for `|q|<=pi`; imposing the
Bethe sector constraint cannot lower it. At q=0 the first unconstrained
particle-hole gap is `4t sin(pi/L)`. Therefore a valid finite-N lower gap is

```
delta_N/t = min(4 sin(pi/L), 4 sin^2(pi/(NL))/sin(pi/L)).
```

It tends to zero and is not a thermodynamic bath gap. With residual norm
eta, it gives the diagnostic estimates
`|error T| <= sqrt(alpha(1-alpha)) eta/delta_N` and
`|error gamma(q)| <= N sqrt(alpha(1-alpha)) eta/delta_N`.
The N=12 estimates are `4.22e-11` and `5.06e-10`. They remain floating-point
diagnostics because rounding errors and the exact ground state are not
enclosed by intervals.

For N=14 the same independently reviewed finite-gap diagnostic gives
`7.74e-11` for T and `1.09e-9` for each gamma. Its independently reconstructed
DFT agrees within `2e-16`, and the canonical reference differs by
`1.65e-14`. The separate audit checked its allocation, empty stderr,
20,058,300-state dimension, exact edge count and all source/input/archive
hashes without rerunning the many-body calculation locally.

N=12 and N=14 are not period-10 compatible. N=10 contains no two-cell balanced
patch either. No listed result is an exact target-defect energy comparison,
and the new sizes do not permit interpolation of period-10 harmonics. The
growing local-response table does not establish `sup_N t T_N < infinity`.

## 3. Independent source algebra and rational certificate checks

[`source_kernel_audit.py`](source_kernel_audit.py) independently constructs
the elementary contact matrices and original sine-clock sources. It keeps
the two exterior patch contacts distinct, with one common origin for the
patch and target period. On four unrelated positive circulant test kernels,
direct subtraction of the full scalar response and changed clocks agrees
with the researcher's Fourier decomposition to `1.2e-16`.

It independently finds positive background coefficients c_r and the static
polynomial range approximately
`[-.010687255681519,-.0000160577262903]`. Those floating-point extrema are
diagnostics; the exact interval certificate is the proof.

[`certificate_audit.py`](certificate_audit.py) reviews the source formulas
and independently verifies the certificate arithmetic. It constructs a
90-decimal rational pi enclosure and degree-138 rational cosine sums,
checking all 30 required reduced-angle trigonometric intervals. It directly
generates `T_n(2u-1)`, converts to Bernstein form using exact Fractions,
and performs its own rational de Casteljau subdivision. The static bound
`-.0107 <= K_0 <= -.00001`, c_r positivity, individual clock caps and
`|dhat|^2 <= .01024` all pass.

For the dynamical bound, every accepted interval polynomial is independently
re-certified: 382 x-boxes for p=1 and 399 for p=3. An independent rational
tail calculation covers x>=10000. The x-box construction and coverage,
outward reciprocal, endpoint monotonicity, and use of nonnegative spectral
weights were reviewed directly. Thus the result is not inferred from the
static cancellation. It proves `K_p(q,x)>=-.011` for all q and x>=0,
for p=1,3, with the actual mode-dependent clock gaps.

[`retarded_spectral_audit.py`](retarded_spectral_audit.py) addresses possible
mode/gap mispairing independently of a completeness check. It diagonalizes
the directly assembled b=9,10,11 contact matrices and compares every one
of 27 excited-mode weight polynomials with its own gap. Maximum gap error
is `3.6e-15`, weight-coefficient error `3.3e-16`. Direct K1/K3 values at 70
representative (q,x,p) points agree within `7.8e-16`.

The p=1 energy and p=3 curvature normalization follows directly from
`(J^2/(omega+J alpha delta))''=2 omega^2/(omega+J alpha delta)^3`.
The shared spectral variable x=J alpha/omega is the same for each changed
clock. The unchanged scalar-background term remains favorable and is
retained. The theorem and its exact hypotheses are in
[`../theory/RESULT.md`](../theory/RESULT.md).

## 4. Reproduction, environment and limits

The numerical audits ran using
`/private/tmp/quartet-20261125-venv/bin/python`, Python 3.12.3, numpy 2.5.5,
scipy 1.18.1, one numerical-library thread. The default local `python3`
lacks numpy. The main independent bath/clock audit took about .18 s and
the mode/gap pairing audit .031 s. Both pure-Python certificate and IAS
artifact audits run with the default Python; the full independent rational
recertification took 8.67 s. All JSON files record raw outputs and the
important checked-source hashes.

```sh
python3 contrib/unbounded_d10_numerics_20261128/audit/certificate_audit.py
python3 contrib/unbounded_d10_numerics_20261128/audit/ias_result_audit.py
/private/tmp/quartet-20261125-venv/bin/python contrib/unbounded_d10_numerics_20261128/audit/independent_checks.py
/private/tmp/quartet-20261125-venv/bin/python contrib/unbounded_d10_numerics_20261128/audit/compact_builder_audit.py
/private/tmp/quartet-20261125-venv/bin/python contrib/unbounded_d10_numerics_20261128/audit/source_kernel_audit.py
/private/tmp/quartet-20261125-venv/bin/python contrib/unbounded_d10_numerics_20261128/audit/retarded_spectral_audit.py
```

No audit establishes a uniform local susceptibility, convergence of the
eta expansion through eta=1, a connected same-background microscopic
remainder bound, all-word selection, charged/finite-port matching, dressed
logical bands, or a compact unitary CFT with unbounded Virasoro c. The
new source certificate covers the balanced patch only. It changes no
physical dimension, literal term count, independent coupling count or
microscopic coefficient hierarchy.

## 5. Follow-up: determinant heat kernel and precision failure

After the first published checkpoint, the compute researcher derived a
roots-of-unity-filtered Cauchy–Binet expression for the exact fixed-q
connected heat kernel. The auditor independently checked its prefactor
`L^2/N`, residue `ell+N(L-1)/2 mod L`, and subtraction of `N alpha_N^2`
only for the canonical q=0 channel. The filter retains every Bethe subset;
it does not repeat the invalid nonzero-q two-particle-hole truncation.

[`determinant_kernel_audit.py`](determinant_kernel_audit.py) compares that
formula with the independently diagonalized gap bath, using normalized
Fourier sources rather than Bethe form factors. Every N=4,6 momentum
agrees at tau=0,.25,1,4 within `3.03e-14`. It independently reproduces
the large-time float64 failure: at tau=16 the maximum absolute error is
`4.20e-5`, despite a positive exact kernel many orders smaller.

An independently implemented Decimal complex LU determinant, trigonometric
Taylor series and Machin pi calculation then recomputes four selected
tau=16 cases at 50 and 80 decimal digits. The worst relative change is
`1.1e-20`, and all agree with the dense-bath spectral values within
`2e-14` relative error. In particular, at N=6,q=pi the kernel is
`1.434504390964001937639071...e-17`; its 50-to-80-digit change is
`1.86e-22` relative. This tiny check took about .30 s and requires no
additional high-precision package. These precision comparisons are not
outward-rounded interval enclosures.

The theory researcher's finite-sector-gap dynamic program is also checked
independently in [`sector_gap_audit.py`](sector_gap_audit.py). This audit
constructs translation-orbit character bases directly from the gap
Hamiltonian, diagonalizes every N=4,6 momentum block, and checks their
dimensions and first excited energies. Every sector dimension matches
the DP, and the gap values agree within `1.2e-14`. The DP's endpointwise
interval minimum, residue constraint and exclusion of the unique q=0
ground subset were reviewed. The positive spectral kernel implies the
finite-N tail bound `integral_T^infinity K_q(tau) d tau <= K_q(T)/delta_q`.
It uses a sector gap at that finite size, never a uniform bath gap.

This follow-up validates an identity, exhibits a failed ordinary-precision
implementation, and repairs selected tiny cases. It does not provide an
integrated susceptibility, stable large-N quadrature, controlled tail
evaluation, or an N=20 period-10 result. Those remain a next algorithmic
task. Reproduce the new checks with the same numerical environment:

```sh
/private/tmp/quartet-20261125-venv/bin/python contrib/unbounded_d10_numerics_20261128/audit/determinant_kernel_audit.py
/private/tmp/quartet-20261125-venv/bin/python contrib/unbounded_d10_numerics_20261128/audit/sector_gap_audit.py
```
