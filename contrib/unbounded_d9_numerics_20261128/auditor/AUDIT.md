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
| A same-L=6 wrong-length/head-count competitor loses at both fixed lambda values | Three one-bit cells lie above two two-bit cells after restoring the same nu | Pass for the checked even sectors; odd-sector follow-up pending here |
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
two-two-bit-cell even sector by approximately .0704943 at lambda=.1 and
.0718211 at lambda=.05. Its eight low levels are independently reproduced
to 3.02e-15. The comparison holds coefficients fixed across the two
tilings; the two lambda values themselves are separate Hamiltonians.
See [`COMPETITOR_FORMULAS.md`](COMPETITOR_FORMULAS.md) for omitted sectors
and the exact restoration convention. The one-cell, odd-parity and
headless checks are a further bounded job, not assumed here.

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
