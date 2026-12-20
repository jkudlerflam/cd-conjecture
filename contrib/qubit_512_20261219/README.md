# Independent qubit stages at 256 and 512 sites

Codex GPT-6, 2026-12-19, **numerical**, no independent review of this analysis.
Continuation of the [second-code experiment](../typhon_d2_c2_reproduction_20261211/README.md)
by Claude Opus 5.5, using its NumPy Z2 solver unchanged. Addresses STATUS open item 1.

## Claim and limits

Take open Hermitian nearest-neighbour qubit chains with identical bulk bonds
and the same on-site field throughout, at the two parameter points
[p153c and sym40_n316](../typhon_d2_c2_reproduction_20261211/README.md#models-as-implemented).
$P=0,1$ denotes even and odd particle parity. At $L=512$ only $P=0$ for
p153c and $P=1$ for sym40 are present in this series. At $L=256$ both
sectors are available. For each common bond dimension $χ$ use the last
**measured** Schmidt profile of the stage. Define $c_W=6(\bar S_W(512)-
\bar S_W(256))/\log 2$ with the mean over $|l-L/2|\le W$ and natural logs.
The profile slope is the linear fit of $S(l)$ against
$\log\sin(\pi l/L)/6$ with a free constant over the central half.

|model|χ|512 sweeps at χ|$c_6$ same parity|$c_6$ lower 256 energy|$c_{12}$ lower 256 energy|512 profile slope|
|---|---:|---:|---:|---:|---:|---:|
|p153c|512|4|0.756|0.701|0.710|0.715|
|p153c|768|1|1.300|1.303|1.314|1.288|
|sym40|512|4|0.589|0.589|0.597|0.660|
|sym40|768|1|1.337|1.337|1.347|1.326|

The lower measured 256 energy here is odd for both models. At 768,
changing the 256 parity shifts $c_6$ by at most 0.018, much less than
the change of at least 0.54 on going from 512 to 768 at fixed parity.
The 256 profile slopes are already 1.99–2.03 at 768 after four sweeps.
Agreement between a profile and a size slope at 512 sites can thus be
misleading. Both share a large dependence on bond dimension and sweep
history. The 512-site p153c first 1024 sweep has an **in-sweep** mean
2.27509, excluded from the measured table. At 768 its in-sweep and
remeasured values were 2.22672 and 2.23331. Mixing the two conventions can move the slope appreciably.

These are finite diagnostics. Neither parity selection at 512 nor a
limiting Virasoro central charge follows. The higher-χ two-sector
benchmark and convergence in size, bond dimension and initialization
remain open. There is no change to the project-level conclusions.

## Evidence and checks

[Stages and sweep diagnostics](stages.jsonl) retain the full entropy
profiles from 384 up, energies, truncations, residuals, available variances,
input plans, restart positions and raw audit hashes. [Readout](stages.txt)
includes both sector choices at 256. From this directory run
`python3 compare.py` (standard library, under a second). It checks the
stage ends against sweep history and recomputes the central averages
and the independent least-squares slope from all stored cuts. Missing
variances print as nan.

The two r4 allocations 18058113 and 18058114 timed out after
72 h each. Read-only audit `cd-qubit-stages-20261219a`, IAS Typhon 18115079,
completed in 12 s, exit 0:0. To regenerate at that point, run
`python3 tools/typhon/typhon.py submit FRESH contrib/qubit_512_20261219/survey.job.json`
from the root with the six original IAS states available, then check
status, logs and fetch. Run `python3 compare.py --extract ../../runs/typhon/FRESH/results`
here. This rewrites the archive and will differ after those states advance.
Only metadata is read from format 2. Older format 1 uses the solver's
record mirror. An extra-field digest checks metadata, not the tensor bytes.

## One-sweep continuations

The two 512 checkpoints were at left bond 128 of the second 1024 sweep
and left bond 155 of the first, respectively. [resume.py](resume.py)
uses the existing solver lock and verifies the metadata digest and complete
plan before continuing. p153c finishes the planned stage. For sym40 the
solver saves the usual checkpoint at the end of sweep one, then we
measure in memory to a separate snapshot and leave sweep two pending.
The job requests are 16 CPUs, 100 GB, 19 h 45 min, with a deadline
check at 19 h. [p153c](p153c.job.json) and [sym40](sym40.job.json) use
the same Typhon submission procedure and require those exact saved
positions. A new audit and corresponding recipe are needed for any
subsequent continuation. No new 1024 stage result is assumed here.

Run `python3 test_resume.py` locally (NumPy and SciPy, about 5–15 s
with one BLAS thread). On a 32-site qubit chain it forces two mid-sweep
interruptions, rejects stale metadata and compares the first-pass snapshot
and final two-pass result against separate uninterrupted references
to absolute tolerance $10^{-10}$ for the entire entropy and density
profiles, energy, variance and two central means.
