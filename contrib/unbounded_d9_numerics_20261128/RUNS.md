# IAS runs

## Baseline reproduction

Run `uc28-d-baseline-20261128t2346`, Slurm **17797308**. Submitted 2026-11-28
23:43:32 UTC (run-name suffix is an identifier, not the actual start time). [Recipe](pilot.job.json), [driver](pilot.py).
Snapshot upload hash was verified by the driver. Allocation request:
1 CPU, 2 GB, 5 minutes on typhon/physics/short; no stochastic seed.

This reproduces published local grammar, n=1,2 two-cell conversion
coefficients, quartic terms, clock distortion, n=1 finite-lambda spectra,
and full physical L=2,3 ring selector checks. The different checks have
their original different parameters; this is a calibration, not a new
certified band schedule. 

**Observed completion:** `COMPLETED`, exit `0:0`, 5 seconds on
`typhon-node28`, one allocated CPU. Runtime JSON and empty stderr inspected;
all six groups passed. Numerical driver runtime 3.75 seconds.
[Accounting](data/baseline/accounting.psv), [raw results](data/baseline/pilot.json),
[source hashes](data/baseline/source_hashes.json),
[compact full source snapshot](data/baseline/snapshot.tar.gz).

Archive SHA-256: `8eefc3c9b7dc0cc4301352179fe0fb7c4fbb0e5323e29a3cb0fdf2777b880309`.

- 6642 local transition contexts; exact Hermiticity/charge checks; no
  two-cell leakage at n=1,2.
- n=2 hopping relative error 3.09e-16; complete Fock quadratic reconstruction
  relative error 9.87e-11, limited by scalar cancellation.
- n=1 fourth-order error 8.3144e-10 at lambda=.12 and 1.3017e-11 at .06;
  ratio about 63.87. Eigensolver residuals below 7.5e-15.
- Separate selector check included all 81 and 729 physical words on L=2,3
  rings and passed all competing-sector inequalities.

This is reproduction of existing code, not the separate independent
implementation now underway. Different checks use their stated different
parameters and are not combined into one purported certified member.

## First finite-suite attempt (failed output serialization)

Run `uc28-d-finite-audit-20261128t2349`, Slurm **17797319**, submitted
2026-11-28 23:47:49 UTC. Observed `FAILED`, exit `1:0`, 3 seconds on
`typhon-node11`, 1 CPU/2 GB. The first n=2 open lambda=.12 dense charge
blocks finished with residuals <=1.46e-14, but writing JSON failed on
`numpy.bool_` in selector metadata. No completed numerical result from
this run is used. Fix: convert the selector result to a Python bool.
[Error](data/finite_failed/17797319.err),
[accounting](data/finite_failed/accounting.psv),
[source archive](data/finite_failed/snapshot.tar.gz). A fresh-name rerun
will use the corrected bytes and include all no-code charge blocks.

## Corrected finite suite: new audited n=2 results

Run `uc28-d-finite-audit-v2-20261128t2351`, Slurm **17797333**. Submitted
23:50:28 UTC; completed23:50:39 UTC, state COMPLETED, exit0:0, elapsed10s,
node typhon-node26, one CPU/2GB. [Recipe](finite_suite.job.json),
[driver](finite_suite.py), [all results](data/finite/comparison.json),
[accounting](data/finite/accounting.psv), [source hashes](data/finite/source_hashes.json).
Archive SHA256: `a3a54bc0ed091c3c2ea632b6b4a617568881dab85750f124554c3901a5181942`.
The six calculations total8.25s. Empty stderr. Full16-state open and periodic
spectra and full8-state wrong-cell spectra agree between independent
assemblers at <=1e-14. [RESULTS.md](RESULTS.md) records convergence and
qualified finite-sector conclusions.
