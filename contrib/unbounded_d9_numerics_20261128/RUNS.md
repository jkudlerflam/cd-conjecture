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

## First precision-suite attempt (failed endpoint indexing)

Run `uc28-d-precision-20261128t2354`, Slurm **17797344**, submitted
23:52:43 UTC. Observed FAILED1:0, elapsed7s, typhon-node11,1CPU/2GB.
The code used negative indexing of an mpmath column vector as if it were
NumPy. Its end amplitude evaluated to zero, producing zero source/visibility
and ultimately a NaN normalization. These intermediate matrices are not
scientific results. Fix: explicit endpoint v[n] plus nonzero-source checks;
then independent full-matrix comparison against the literal resolvent and
60/80-digit convergence. [Failure log](data/precision_failed/17797344.err),
[original snapshot](data/precision_failed/snapshot.tar.gz).

## Corrected precision and finite competitors

Run `uc28-d-precision-v2-20261128t2356`, Slurm **17797361**. Submitted
23:55:35 UTC; COMPLETED0:0 at23:55:49, elapsed13s, typhon-node26,
1CPU/2GB. [Recipe](precision_suite.job.json),
[precision comparison](data/precision/precision_comparison.json),
[accounting](data/precision/accounting.psv),
[exact source hashes](data/precision/source_hashes.json).
Archive SHA256: `80b50f208a97ec353c3bb4f8f05f0e06b56d0ef6f5bff165d8d53ab0f87a73c4`.
Full-Fock local K2 and its scalar-subtracted quadratic/quartic/higher
parts agree at60/80digits; smallest relative precision margin for the
higher remainder is2.09e-38. Direct literal K2 matches within6.42e-17
and8.40e-19 at the two points. All positive/negative parity checks for
three specified L6 tilings and the full one-cell competitor completed.
These do not exhaust all microscopic sectors.

## First M3 run: completed, eigenbasis polishing required

Run `uc28-d-m3-20261129t0000`, Slurm **17797377**, submitted Nov28
23:58:33 UTC, COMPLETED0:0 after49s, typhon-node27,1CPU/4GB. Run names
are identifiers, not authoritative timestamps. Full84672-state even
sector and64-state Fock band computed at unchanged lambda=.1,.05.
[Raw results](data/m3_raw/three_cell_comparison.json) show O(lambda^4)
matching, but manager inspection found ARPACK vector Gram errors up to
5.34e-4 despite residuals<1e-14. Those polar matrices/overlap minima are
superseded by the same-parameter QR/Rayleigh–Ritz rerun. Raw source,
results and accounting are preserved for transparency.

The independent mpmath compatibility part is valid: the old source fails
on1.3.0; an in-memory explicit-endpoint correction passes and reproduces
all saved70-digit roots exactly. [Both outcomes](data/m3_raw/compatibility.json).
The coordinator authorized the narrow source correction in old checks.py
and explanatory oldREADME note; historical checks.json is unchanged.

## Final polished M3 validation: completed

Run `uc28-d-m3-polished-20261129t0003`, Slurm **17797422**, submitted
Nov29 approximately00:03 UTC. Same physical inputs and1CPU/4GB/5minutes.
All returned vectors are QR-orthonormalized, checked for full rank, and
Rayleigh–Ritz diagonalized before forming the low-band polar frame.
The job also validates the actual fixed old source and independently
assembles the new point's open two-cell coefficient for an additional
comparison with the arbitrary-precision implementation.

**Final validation:** job17797422 COMPLETED0:0, 82s on typhon-node46,
1CPU/4GB, start2026-11-29 00:03:18 UTC and end00:04:40 UTC.
[Accounting](data/m3/accounting.psv), [matching](data/m3/three_cell_comparison.json),
[full source hashes](data/m3/source_hashes.json),
[independent final audit](auditor/final_audit.json).
Archive SHA256: `4094711107503644b79d922e7d6a318affb5bc6d76f2f42c117457bb367ad646`.
Empty stderr; all assertions pass. Polished Gram error<=3.22e-13,
residual<=9.99e-15, input-basis min singular value>.99973. Full-Fock errors
are1.90780329e-11/.1 and1.18960846e-12/.05, ratio16.03724, power4.00335.
Both historical70-digit records exactly reproduced from corrected source.
Independent new-point open K2 agrees with MP within6.42e-17 after removing
the explicitly added readout. This run supersedes unpolished M3 quantities.

## Final allocation inventory

| Job | State / exit | Elapsed | CPUs / memory | Role |
|---|---|---:|---|---|
|17797308|COMPLETED /0:0|5s|1 /2GB|Prior-code calibration|
|17797319|FAILED /1:0|3s|1 /2GB|NumPy boolean output bug; preserved|
|17797333|COMPLETED /0:0|10s|1 /2GB|New independent two-cell and L6 checks|
|17797344|FAILED /1:0|7s|1 /2GB|mpmath endpoint indexing; preserved|
|17797361|COMPLETED /0:0|13s|1 /2GB|60/80-digit coefficients, effective sizes, parity competitors|
|17797377|COMPLETED /0:0|49s|1 /4GB|Raw M3; eigenbasis polishing required|
|17797422|COMPLETED /0:0|82s|1 /4GB|Accepted polished M3 and corrected-source validation|

All Team D allocations have ended. No monitoring automation or unattended
job remains. The two failed attempts are implementation failures, not
scientific no-go results. Small reference-sea covariance, exact rational
support and output-only audits were bounded local postprocessing; all
many-body spectra and high-precision coefficient production ran on IAS.
