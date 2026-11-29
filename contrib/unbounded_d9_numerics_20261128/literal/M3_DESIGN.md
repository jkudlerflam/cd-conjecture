# Measured basis for the three-cell follow-up

2026-11-28 campaign; validated 2026-11-29 UTC. **[Implemented and passed
IAS job 17797422; numerical result in RESULTS.md.]**

The two-cell exact-sector pilot completed in about one second including
process startup and agreed with an independent literal implementation.
Its auxiliary gap exceeds .732 and its low eigenpair residuals are below
6.5e-15. Its second-order cross-port winding term is much larger than the
intended hopping, so simply collecting more two-cell levels will not
answer the bulk question. The next informative fixed-coefficient size is
three cells, provided the independent high-precision finite-g coefficient
check still supports a meaningful mode comparison.

Use `ring_three_cell.json` without retuning: physical n=2, q=.5, w=.8,
D=1, Delta=.5, g=.1, td=.01, chi=2.5e-9; phases pi/4,0,pi,pi/2;
lambda=.1 and .05 define the same two Hamiltonians as the M2 run. Physical
length is nine sites, not an encoded dimension. All 84,672 even-token
literal states and 64 Fock code states remain. Charge-block dimensions are

| Physical charge | -2 | 0 | 2 | 4 | 6 | 8 | 10 | 12 | 14 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Dimension | 324 | 2619 | 9234 | 18549 | 23220 | 18549 | 9234 | 2619 | 324 |
| Low code states | 0 | 1 | 6 | 15 | 20 | 15 | 6 | 1 | 0 |

The current literal script builds the physical sparse matrix directly and
uses charge-block sparse Hermitian eigensolvers. It does not factor the
entire 84,672-state reduced resolvent. Every charge block also includes an
extra eigenpair to measure separation from auxiliary states; the no-code
charges are independently checked above the low band. The number of
Lanczos vectors scales with the requested low-band rank, with fixed seed
and explicit residual checks. The M2 timing is a correctness measurement,
not a claimed M3 runtime forecast; a bounded IAS pilot is warranted.

Compare each complete 64-state polar-frame matrix, after its own vacuum
scalar subtraction, to `lambda² * matrix_K2_centered` produced by
`solver/effective_chain.py` from the finite-g high-precision open-pair
coefficient. This ordinary physical tensor embedding includes the correct
wrapping parity automatically. It retains every Fock coefficient, not
only the zero- and one-particle sectors. There is no M3 K4 claim: the
leading mismatch should be O(lambda^4), including connected three-cell
port processes. Halving lambda tests that scaling at fixed coefficients.

The nominal leading slow-mode energy scale is roughly 4.4e-11 at
lambda=.1 and 1.1e-11 at lambda=.05. Record absolute eigenpair residuals,
independent coefficient precision, matrix errors, all charge-sector gaps
and the full spectrum. A level difference comparable with these errors
is unresolved. In particular use the *smallest adjacent spectrum gap*,
not just a larger one-body spacing, in the precision decision. Do not fit
central charge to three cells or reinterpret finite-band counts as c.

The moderate point has no published global ground-sector certificate.
The same-L6 wrong-length check excludes one even-token competitor only;
odd parity and broader sector partitions require their own checks. M3
selected-sector data do not change that qualification. The complete
finite-g Fock operator remains a useful comparison even if a quadratic
symbol normal ordered about the empty vacuum loses roots: a density
interaction can shift the relevant finite-density quadratic reference.
An empty-vacuum root count alone is not a stopping or CFT criterion. A
larger calculation still requires a resolvable, explicitly identified
full-Fock observable rather than a search for unsupported tiny splittings.

`compare_three_cell.py` implements that postprocessing. It requires all
three source JSON files: the literal M3 output, the finite-g pair
coefficient record and the effective-chain record. It verifies n, d,
q/w/D/Delta/g/td/chi, the actual four phases, the lambda list, the
hL=lambda²chi rule and the zero-head-energy convention. The pair scalar
is restored only for the separate raw-energy comparison; each operator's
own vacuum scalar is removed for the primary full-Fock comparison.
All charge-sector spectra and excitation gaps are retained. The default
100-times-eigenpair-residual gate is explicitly a numerical diagnostic,
not an interval bound. The pair coefficient may be computed at arbitrary
precision, while the effective-chain assembly and this postprocessor use
complex128 after high-precision scalar subtraction.

```sh
python contrib/unbounded_d9_numerics_20261128/literal/compare_three_cell.py \
  --literal ../results/ring_three_cell.json \
  --effective ../results/effective_chain.json \
  --coefficient ../results/finite_g_pair.json \
  --output ../results/three_cell_comparison.json
```

## Mandatory eigenspace polishing found during the pilot

The first M3 attempt, IAS job 17797377, completed normally but failed an
important validation check: complex ARPACK returned nearly degenerate
low vectors with Gram error 6.59e-5 at lambda=.1 and 5.34e-4 at lambda=.05,
despite individual eigenpair residuals below 9.4e-15. Such vectors cannot
be treated as an orthonormal spectral basis when interpreting code
projection eigenvalues. Those outputs are retained as a numerical
failure/control and are not the final accepted M3 comparison.

The corrected solver performs economic QR on **all count+1 returned
vectors**, diagonalizes the actual literal Hamiltonian in that
orthonormal subspace by Hermitian Rayleigh-Ritz, and only then discards
the auxiliary vector and constructs the low-band polar frame. Raw and
polished Gram errors, eigenpair residuals, Ritz shifts and the small
anti-Hermitian roundoff of the projected matrix are recorded. A Gram
error below 1e-11 is required. Singular values of the small QR triangular
factor also verify that the raw returned subspace is well conditioned:
minimum singular value must exceed .5 and condition number be below 3.
The M3 postprocessor requires this metadata
and rejects unpolished data. No physical coefficient was changed for the
rerun; this is a numerical eigenspace correction.

## Completed outcome

The corrected same-parameter run **17797422** completed `0:0` in 82
seconds, with the literal solve taking 74.53 seconds. Minimum raw-subspace
singular value exceeded .9997329, condition number stayed below 1.000535,
and polished Gram error was at most 3.22e-13. The full centered Fock errors
against lambda²K2 are 1.90780329e-11 and 1.18960846e-12 for lambda=.1,.05,
respectively; their ratio is 16.0372. The full comparison, actual residuals,
unresolved small gaps and exact finite selected-sector band qualification
are recorded in [RESULTS.md](RESULTS.md). No further IAS job remains for
this literal subtask.
