# Independent numerical audit, first completed checkpoint

2026-11-28. **[Numerical, independently checked by a second agent; no
independent human review.]** Auditor `/root/auditor`, requested model
`gpt-6-astra`, reasoning `max`.

## Allocation and provenance

IAS job 17797333, run `uc28-d-finite-audit-v2-20261128t2351`, completed
with exit 0:0 in 10 seconds on one CPU with 2 GB allocated. The manager
retrieved the actual source snapshot, hashes, accounting and outputs in
[`../data/finite/`](../data/finite/). The earlier job 17797319 stopped on
an author's NumPy-bool JSON serialization error; it supplies no completed
scientific result and was superseded by this fresh run.

The independent script does not import the author's model or assembler.
It builds all letter transitions, uses a different physical basis order,
constructs every orthonormal Fock code vector, computes K2/K4 via a
wave-operator recursion and uses an SVD polar rotation for the exact low
subspace. The optional baseline author comparison happens afterward.
[`compare_results.py`](compare_results.py) recomputes matrix and spectral
discrepancies using only the Python standard library and saves input hashes.

## Decisive checks

| Claim and scope | Result | Audit status |
|---|---|---|
| Explicit d=9 Hermitian nearest-neighbour bond, one-site TI by repetition | Hermiticity error zero; 6642 independently enumerated four-site transition contexts preserve every boundary and forbidden-bond label, charge and head number | Pass, literal finite algebra |
| Two-cell physical code uses all 16 Fock states, orthonormal in 2448-state even-token sector | Gram error <=3.34e-16; zero-port code residual <=3.62e-15; no transition leakage | Pass, exact-sector implementation |
| Baseline full-Fock g4 coefficient is nonquadratic | Quartic norm 6.829537391486191e-11; residual beyond quartic 6.03e-23 | Pass, independent coefficient reproduction |
| Baseline q=.21,w=.4,D=2,Delta=3,g=.13,t_d=.08 is a two-mode point at zero readout | Literal g² Fock coefficient gives root moduli .2180810,.2798459,3.5733954,4.5854516 | Fails as a proposed two-mode point; no roots lie near the unit circle |
| Full finite-lambda baseline agrees with canonical K2/K4 | Fourth-order errors scale approximately as lambda^6 across .12,.06,.03 | Pass, coefficient/matching diagnostic |
| New moderate ring M=2 has the literal finite spectrum claimed by author | All 16 eigenvalues independently agree to 2.67e-15; full K2/K4 entries to 1.22e-17 | Pass, finite invariant sector |
| New ring M=2 can stand in for the bulk open-bond effective chain | Its two-port cross K2 has nonscalar norm 1.9735769e-4 | Fails as a bulk proxy; this is a short-ring winding contribution |
| Specific same-L=6 wrong-length/head-count competitors lose at both fixed lambda values | Three one-bit cells and one five-bit cell lie above two two-bit cells after restoring the same nu; all parity sectors checked for these tilings | Pass for these complete tilings, not every sector |
| The moderate diagnostic satisfies the published global sector theorem | q=.5>1/4, w=.8>1/2, Delta=.5!=3, and the port inequality fails | Does not qualify; global ground-sector status unknown |
| Thermodynamic compact unitary CFT with c=2 or unbounded c | No finite-size scaling or infrared theorem supplied by these matrices | Unknown; no c estimate made |

## Quantitative reproduction

The baseline open point uses chi=.2 in h_L=lambda² chi. The large field
is intentional for checking field-square and mixed fourth-order terms.
All 16 exact low eigenvalues agree with the author within 9.86e-15.
Independent K2 and K4 maximum entry differences are 1.05e-17 and
1.74e-18, respectively. Its independent fourth-order errors are:

| lambda | Error in full canonical matrix | Error/lambda^6 | Largest eigenpair residual |
|---:|---:|---:|---:|
| .12 | 2.56779e-9 | 8.59949e-4 | 1.37e-14 |
| .06 | 4.02300e-11 | 8.62268e-4 | 1.21e-14 |
| .03 | 6.29620e-13 | 8.63676e-4 | 1.22e-14 |

The last remainder is only about 52 times the eigenpair residual, so the
table supports sixth-order scaling at this range without claiming more
digits than the residual warrants. Its low-band separation from the
first omitted state is >=.8573 and code overlap singular values exceed
.9999993. The full-Fock g² coefficient, with the vacuum scalar subtracted,
independently yields a hopping norm 4.83369164808e-13 per lambda² at
g=.13. The closest zero-field reciprocal-polynomial root is .72015 away
from unit modulus. This decisively rejects its use as a two-mode example
at the stated point; it does not refute other parameters or the family.

The resolvable periodic diagnostic fixes n=2,q=.5,w=.8,D=1,Delta=.5,
g=.1,t_d=.01,chi=2.5e-9 and the matched phases. At lambda=.1,.05, the
complete 16-state low spectra agree to 2.67e-15, and independent canonical
K2/K4 maximum entry errors are 1.15e-17/1.22e-17. Its fourth-order
remainders are 3.105995e-9 and 4.842154e-11, with error/lambda^6 near
.00310. Largest independent eigenpair residual is 5.74e-15; the omitted
even-sector band remains at least .7324 above the low band.

The cross-port nonscalar K2 norm 1.9735769e-4 is about 1189 times the
leading open-pair hopping scale 1.66001e-7 per lambda². This quantitatively
explains why the well-resolved two-cell ring spectrum cannot be treated
as bulk dispersion evidence. In linear Jordan-Wigner order a physical
wrapping hopping carries -(-1)^N, giving antiperiodic fermions for even
N and periodic fermions for odd N. Consequently, higher polynomial
degree in the full-Fock ring operator is not by itself a bulk interaction.

Comparison artifacts: [`open_comparison.json`](open_comparison.json),
[`ring_comparison.json`](ring_comparison.json), and
[`wrong_comparison.json`](wrong_comparison.json). The stored Frobenius
matrix discrepancy is a conservative upper bound on operator norm; it is
distinct from the maximum-entry discrepancy reported above.

## Fixed-length competitor and precision qualification

Both L=6 tilings use the family-n=2 phases and the same physical
coefficients, including

    nu = 1+q² - 4(e_2+1+q²) = 1.21238860818403.

The script's subtracted energy is restored as E_physical=E_reported+
M(e_m+nu). The three-one-bit-cell even sector is above the selected
two-two-bit-cell even sector by .0704940096 at lambda=.1 and
.0718208082 at lambda=.05. These values are recomputed solely from the
independent outputs in [`sector_gaps.json`](sector_gaps.json). Its eight
low levels are independently reproduced
to 3.02e-15. The comparison holds coefficients fixed across the two
tilings; the two lambda values themselves are separate Hamiltonians.
See [`COMPETITOR_FORMULAS.md`](COMPETITOR_FORMULAS.md) for omitted sectors
and the exact restoration convention. The completed one-cell, odd-parity
and headless follow-up is recorded below.

For the separate baseline q=.21 point, the exact selector gamma is
3.45614295779e-6, with sufficient lambda threshold 4.88772424441e-7.
The conservative schedule chooses 2.44379225034e-7. Applying that lambda
to the independently reproduced hopping scale gives about 2.89e-26.
Direct double-precision diagonalization of order-one microscopic matrices
cannot resolve that payload scale. A failed sufficient bound is not a
proof that a diagnostic point has the wrong ground sector; a separately
certified schedule cannot confer its guarantee on that point.

## High-precision solver implementation review

`../solver/port2_mp.py` was independently read after the literal audit.
Its charged-cell hopping, A parity signs, endpoint switches, finite-g
conversion and source endpoints X_n,D_0 agree with the explicit rules.
The port phases are correct. At second port order the excited pair
Hamiltonian is exactly the tensor sum of these complete charged cells,
so the full charge-resolved spectral sum is legitimate; it does not
discard Fock sectors. The file's `matrix_K2` excludes chi F, which must
be subtracted from a literal K2 before comparison. Source and eigensystem
residuals alone do not certify a tiny scalar-subtracted interaction;
precision-repeat data remain necessary. The reviewer independently
derived the odd-N PBC/even-N APBC wrapping convention used by the
many-cell effective solver. These are implementation checks, not yet a
high-precision numerical result in this audit record.

The first numerical precision job (17797344) subsequently exposed an
implementation API error that this initial formula review missed:
`v[-1]` was used on an mpmath column matrix. The official mpmath 1.3.0
[`_matrix.__getitem__` source](https://raw.githubusercontent.com/mpmath/mpmath/1.3.0/mpmath/matrices/matrices.py)
maps that index to the dictionary key (-1,0), does not normalize it, and
returns zero for a missing key. Both solver endpoint reads were replaced
by `v[n]`, with positive visibility/source assertions. The failed zero
matrix is invalid data; a fresh run and literal comparison are required.

The same source check identifies a separate compatibility problem in
`markerless_all_n_20261118/checks.py:275`: its mpmath `mp_blocks` routine
assigns H[-1,n] and H[n,-1]. In this API those entries are outside the
declared matrix indices and are ignored by subsequent nonnegative-index
loops. That old high-precision reproduction path requires an explicit
index fix and rerun in the actual runtime before its saved root record can
be called independently reproduced. This finding concerns a numerical
implementation; it does not by itself refute the all-n algebraic proof.
The numpy negative indices in `response.py` and the literal clock code
are valid and are a different API. `mp_index_probe.py` records the exact
runtime behavior without depending on either physical implementation.

The subsequent bounded compatibility run (IAS job 17797377) resolves
this issue: under mpmath 1.3.0 the old function fails, while the one-line
explicit-index correction passes and reproduces every printed saved
70-digit root and both pair-sum margins exactly. The saved numerical
record is confirmed; the old source needs this reproducibility fix.
See [`MPMATH_INDEXING.md`](MPMATH_INDEXING.md). This auditor did not edit
the prior contribution's files.

## Completed precision and omitted-sector follow-up

IAS job 17797361 (`uc28-d-precision-v2-20261128t2356`) completed with
exit 0:0 in 13 seconds on one CPU/2 GB. The first zero-source precision
job is superseded. See [`../data/precision/`](../data/precision/).

The corrected high-precision full-Fock K2 agrees with the literal
double-precision resolvent to 6.42e-17 at the resolvable point and
8.41e-19 at Team C's q=.21,w=.4,D=8,Delta=3,g=.13,t_d=1.5625e-5
point. The auditor separately recomputed the 60/80-digit coefficient
differences with Python Decimal at 120 digits, without mpmath or numpy.
[`precision_comparison.json`](precision_comparison.json) reproduces all
reported comparison values. Relative to each coefficient's largest
entry, the resolvable higher-Fock part changes by 1.35e-49 and Team C's
by 2.09e-38. These are numerical precision checks, not interval bounds.

At the resolvable point the exact-in-g, port-second-order empty-vacuum
quadratic symbol has four roots. Its smallest slope per lambda² is
4.73713794675e-9, while the full pair nonquadratic norm per lambda² is
5.78264800920e-9. Their ratio is about 1.22. This raw operator-norm ratio
does not establish weak interactions; a mode-resolved forward matrix and
all omitted contributions require separate bounds.

At Team C's stated g=.13 point, the empty-vacuum quadratic part of the
complete K2 has only two roots, with the other reciprocal-polynomial
radii approximately 412.264 and .00242563. This diagnoses a limitation
of that Gaussian truncation. It is **not** a proof of loss of two modes
in the interacting theory: normal ordering with respect to a finite-density
reference changes the quadratic part. In particular the independently
derived half-density contraction is

    Delta h_ik = (1/2) sum_j U_ext_(ij,kj),

where H4=(1/4) sum U_ext_(ij,kl) c_i^dagger c_j^dagger c_l c_k. For
the dominant density coefficient -6.033e-16 this gives a negative shift
near -3.017e-16 on each involved orbital, comparable with the positive
empty-vacuum onsite shifts. The solver's resulting four-root diagnostic
must be labelled a half-density reference calculation: it is not the
actual Fermi-sea covariance, a self-consistent self-energy, or an RG
proof. Full Fock information remains necessary in either convention.

The independently implemented `competitor_grounds.py` completed all
charge blocks of the previously omitted parities. Energies below include
the same physical nu=1.21238860818403 and h_L=lambda²(2.5e-9):

| Physical L=6 sector | States including both parities | Minimum at lambda=.1 | Minimum at lambda=.05 |
|---|---:|---:|---:|
| Two cells with two bits each | 3600 | -.0566641050293 | -.0564786706216 |
| Three cells with one bit each | 8000 | .0138299045724 | .0153421375808 |
| One cell with five bits | 960 | -.0374737767975 | -.0374737767975 |
| Inert all-R0/headless minimum | -- | 0 | 0 |

The two-cell odd-parity minimum is .30978903695; its port is identically
zero, as derived before the run. The wrong-length three-cell odd minimum
is .51951059412 at lambda=.1 and .52002519154 at lambda=.05, so its
minimum is also in the even sector already reproduced twice. The
five-bit cell's charged minimum is .1782489043; the all-zero W clock
therefore is its true full-cell ground. The largest eigenpair residual
among these omitted-sector checks is 8.60e-15. The closest of these
competitors remains above the selected sector by .0191903282/.0190048938.

This closes the parity omissions for these three particular complete
tilings. Other unequal-length tilings, zero-data cells and mixed dead/live
sectors on L=6 have not all been minimized, and no thermodynamic selection
statement is inferred. The diagnostic still violates the hypotheses of
the published sufficient theorem.

## Final three-cell audit and proof

IAS job 17797422 completed with exit 0:0 in 82 seconds. It supersedes the
initial unpolished M=3 output. The initial complex ARPACK basis had a
Gram defect as large as 5.34e-4 despite small individual eigenpair
residuals. The corrected solver applies thin QR to all requested low
vectors and the auxiliary vector, then Hermitian Rayleigh–Ritz before
trimming or forming the polar frame. The raw smallest singular value is
>=.9997329 and condition number <=1.000535, so no near-rank-deficient
span is being hidden. Polished Gram error is <=3.213e-13 and retained
eigenpair residual <=9.984e-15.

[`final_audit.py`](final_audit.py) independently checks the saved data
without importing the solver or its postprocessor. It verifies the
1,6,15,20,15,6,1 charge counts, all 64 low states, residual and overlap
metadata, outside-code charge blocks, identical coefficients, and charge
excitation gaps. It also recomputes the complete vacuum-subtracted Fock
matrix discrepancy using independent matrix powers: Schatten bounds on
each <=20-dimensional charge block reproduce the reported operator norm.
These floating-point norm checks are not interval certificates.

| lambda | Full centered K2 discrepancy | Discrepancy/lambda^4 | Largest retained residual |
|---:|---:|---:|---:|
| .1 | 1.90780329025e-11 | 1.90780329025e-7 | 9.984e-15 |
| .05 | 1.18960845545e-12 | 1.90337352872e-7 | 9.312e-15 |

The error ratio is 16.0372, consistent with fourth port order (observed
power 4.00335; independent numerical norm bounds give 4.00288–4.00383).
This is a genuine comparison between the literal 84672-dimensional
even sector on nine physical sites and the complete finite-g 64-state
second-order Fock Hamiltonian. It is not a Gaussian-only comparison and
does not include K4 in the approximate Hamiltonian.

The literal band ground has two logical particles at both lambdas.
The smallest adjacent spacings are only 33.1 and 8.86 times the measured
residual at lambda=.1 and .05; individual finest spacings and tiny changes
below the diagnostic resolution floor are not certified. The finite
matrix comparison is accepted without claiming resolved dispersions,
entanglement scaling or central charge.

The independent open-pair assembly at these same couplings agrees with
the 80-digit K2 by 6.41848e-17 in maximum full-Fock entry after subtracting
the stated chi field, with no fitted scalar. This closes the explicit
literal-to-resolvent dictionary for the new parameter point.

[`THREE_CELL_PARITY.md`](THREE_CELL_PARITY.md) supplies a separate exact
finite-sector safeguard. Disjoint three-port supports give total port
norm sqrt(2). A rational clock trial and weighted Gershgorin estimate
give a complete charged-cell gap >=7329/43670. Rank-one interlacing and
min–max then prove exactly 64 lowest even-parity states in the complete
216000-dimensional selected sector, separated from all others by a
positive bound exceeding .0264055270/.0971162052. The manager independently
checked the arithmetic and min–max extension, and the literal worker
checked the support and row bounds. Other tilings are outside this proof.

The same final run directly executes the corrected prior 70-digit root
source. Every printed saved root and both pair-sum margins agree exactly.
The numerical record survives the reproducibility fix.

Final data and input hashes: [`final_audit.json`](final_audit.json).

## Independent finite-density Wick check

The solver's leading-free-sea quartic reorganization was independently
reproduced in [`wick_independent.py`](wick_independent.py) using analytic
2-by-2 occupied projectors, composite Gauss–Legendre integration, direct
derivatives of the Gaussian quartic expectation, and determinant
bisection. No scipy eigensolver, scipy quadrature or author contraction
routine is imported. This bounded calculation took .055 seconds.

At the Team C point the independently integrated covariance agrees with
the solver within 4.89e-15 in maximum entry; the quadratic Wick shift
agrees within 2.96e-30; the four reorganized roots agree within 1.13e-12.
The roots are approximately -2.5912507975, -.4867144333, .4873244042,
2.5906407822. See [`wick_team_c_audit.json`](wick_team_c_audit.json).
This confirms why empty-vacuum quadratic root loss alone is not a failure
of the interacting route.

The complete-Fock cofactor extension was also read independently. Its
sign is the complementary-minor sign from the selected creation and
annihilation positions; covariance rows are annihilation indices and
columns creation indices. Sequential extraction of higher coefficients
and the lift order match the stated CAR convention. That extension has
an algebraic code review plus the solver's determinant-polynomial check;
the second independent numerical implementation here covers the retained
quartic reorganization. Neither reorganization solves the interacting
self-energy or includes finite-port corrections.
