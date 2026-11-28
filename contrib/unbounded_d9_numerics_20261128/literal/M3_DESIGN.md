# Measured basis for the three-cell follow-up

2026-11-28. **[Design following a passed IAS pilot; no M3 result here.]**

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
selected-sector data do not change that qualification. If high-precision
finite-g K2 already invalidates the desired mode structure, finish the
coefficient diagnostic and do not spend a large run seeking microscopic
splittings that the effective calculation does not support.
