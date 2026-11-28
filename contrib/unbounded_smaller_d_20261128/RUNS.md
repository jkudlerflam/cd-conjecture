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

## Seven-state n=3 follow-up

`pilot7_n3.job.json` snapshots all four actual source files and checks
the n=3 full-Fock g²/g⁴ coefficients at carrier mass 2. It also independently
projects the actual LL/RR/field profiles on every payload occupation.
An optional WR1 diagonal is recorded separately as an enlarged-family
control; it is not part of the original seven-state finite seed.
