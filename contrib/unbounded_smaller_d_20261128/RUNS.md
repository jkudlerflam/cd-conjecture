# Team A numerical runs

Manager alone submits jobs
using `python3 tools/typhon/typhon.py`, prefix `uc28-a`, and snapshots all
actual source/input files. Heavy numerical work stays on IAS. A validated
pilot precedes scaling; allocation, exit status, residuals, source hashes
and fetched output will be recorded here.

## Eight-state pilot

- Requested run: `uc28-a-d8-pilot-20261128T2346Z`.
- Recipe: `pilot8.job.json`; literal source `candidate_checks/bond8.py`
  and `candidate_checks/full_fock8.py` are both included.
- Requested resources: 1 CPU, 2 GB, five minutes, typhon/physics/short.
- At 23:45:53 UTC the submission SSH connection had closed with exit 255
  and no Slurm receipt. A status check on the same run is required before
  any retry. No successful allocation is claimed.
- At 23:48:53 UTC a successful connection reported that this remote
  directory did not exist, excluding a duplicate submission under this
  run name. A fresh attempt uses `uc28-a-d8-pilot-20261128T2349Z` with
  the same recipe and resource limits.

### Completed and fetched pilot

The fresh run `uc28-a-d8-pilot-20261128T2349Z` is **COMPLETED, exit 0:0**,
Slurm **17797326**, `typhon-node11`, one allocated CPU and 2 GB,
elapsed 1 second. Status, stdout and stderr were inspected before fetch.
The verified small archive, accounting, runtime, complete observables and
source hashes are retained in `data/d8_pilot/`; the driver download also
remains separately in the ignored `runs/typhon/` directory.

Snapshot SHA-256:
`eb388efdca2979d5539bbd50adde91157fe904df20d073580e10ab899938bb4d`.

| Check | n=2 | n=3 |
|---|---:|---:|
| Literal two-cell basis | 2304 | 16384 |
| Excited basis | 1296 | 9216 |
| Code dimension | 16 | 64 |
| Physical leakage | 0 | 0 |
| Largest solve residual | 2.78e-17 | 2.46e-18 |
| g² Gaussian residual / max hopping | 5.27e-12 | 2.63e-10 |
| g⁴ quartic reconstruction residual | 1.28e-21 | 1.86e-21 |
| max onsite / max hopping | 9905.88 | 613459.34 |

Both formal reductions are full-Fock checks, not finite-coupling spectra.
The default asymmetric tuple produces a very large onsite term. The
unscaled generalized-eigenvalue diagnostic at n=3 reports an infinite
root; that is a conditioning warning, not a physical Fermi point or a
certificate. A direct spectral bound will be used to classify this tuple.
Further eight-state optimization is deferred in favour of n=3 at d=7.
The completed postcheck `candidate_checks/d8_nozero_bound.json` gives
strict numerical Hermitian spectral margins 5.41e-7 (n2) and 7.31e-7
(n3) for `min|eig(mu)|-2||T||`; this establishes the stated fixed-tuple
no-zero diagnostic independently of generalized roots.

## Seven-state n=3 follow-up

`pilot7_n3.job.json` snapshots all four actual source files and checks
the n=3 full-Fock g²/g⁴ coefficients at carrier mass 2. It also independently
projects the actual LL/RR/field profiles on every payload occupation.
An optional WR1 diagonal is recorded separately as an enlarged-family
control; it is not part of the original seven-state finite seed.

### Completed and fetched seven-state follow-up

Run `uc28-a-d7-n3-20261128T2355Z`, Slurm **17797354**, is
**COMPLETED, exit 0:0**, on `typhon-node11`: one allocated CPU, 2 GB,
elapsed one second (solver 0.284 seconds). The job used the current
common-scale generalized-root routine; the d8 archive retains its
original submitted source unchanged.

The n=3 literal basis has 9,216 states, its two-active-head block has
4,096 states, and the code has all 64 payload occupations. Checks:

- No physical leakage; code normalization/eigenstate residual <=2.23e-16.
- Largest resolvent solve residual 2.78e-17.
- g² full-Fock Gaussian residual 4.34e-19, or 1.06e-15 of max hopping.
- Combined leading onsite term 2.17e-19, or 5.31e-16 of max hopping.
- g⁴ full-Fock quadratic-plus-quartic residual 8.68e-19.
- Actual physical hopping / alpha⁴ agrees with the auditor's independently
  derived rational T to 1.05e-17 entrywise.
- Physical field and real/imaginary LL/RR projections pass on all eight
  one-cell payload states. The optional WR1 profile is also measured,
  but the certified six-control n=3 seed sets its coefficient to zero.

This is formal coefficient matching, not a finite-coupling spectrum or
central-charge measurement. The displayed bare n=3 roots in the pilot
have backgrounds off and only two crossings; the separately certified
physical background controls produce the six-root symbol.

Stable small outputs, logs, allocation, source archive and hashes are
in `data/d7_n3_pilot/`. Snapshot SHA-256:
`a353d96247acbd11a8b7a8514205e7045b1d620e3e80b71fe44434fb20a78b15`.
Re-run `verify_pilots.py` for both jobs' provenance and residual checks.
**No Team A IAS jobs remain active.**
