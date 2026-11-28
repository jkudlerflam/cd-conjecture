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
