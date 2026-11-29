# Reproduction and jobs

The first checkpoint uses finite local coefficient calculations. No Team C
IAS job was launched for it. The manager reran all eight entry points with
Python 3.12.3, NumPy 2.5.5 and SciPy 1.18.1 with one numerical worker.
The rational clock, corner and n=4 certificate outputs matched their
saved values. [Verification record with hashes and timing](verification_core.json)

Run the scripts listed in that record from the repository root using the
paths relative to this contribution. Pure standard-library checks include
the clock Sturm and direct-corner interval programs. NumPy and SciPy are
needed for the independent Fock solves. The critical-rung program
reuses the clock researcher's exact carrier inversion, while the auditor
rebuilds its n=4 result separately. The selector checks cover the
physical finite-coupling inequalities and the exact-geometric shortcut.

## Five-flavour WR1 calculations

Three IAS Typhon allocations ran sequentially with one CPU, 2 GB
and five-minute limits on `physics/short`. The first pilot passed its
two continuation steps and 76-decimal residual before the longer
search was submitted. The projective solver also passed a one-mass
[finite pilot](n5/projective/local_pilot.json) before its three-mass
allocation. Every archived job includes the actual source/input
tarball, manifest, accounting, runtime, original logs, raw JSON and
SHA-256 digests. The manager checked the allocation, exit, source
archive and numerical output after fetching.

| Run and archival verification | Slurm | Elapsed | Outcome |
|---|---:|---:|---|
| [Pilot](n5/data/uc29-c-wr1-pilot-1436/verified.json) | 17809544 | 0 s as reported | Completed 0:0. Two accepted steps, high-precision residual <1.0e−60 in units of the leading harmonic. |
| [Nine reciprocal anchors](n5/data/uc29-c-wr1-branches-1438/verified.json) | 17809546 | 3 s | Completed 0:0. Eighteen directed arcs, 3,780 accepted steps, largest polished four-node residual <2.024e−58. |
| [Trace constraint at three masses](n5/data/uc29-c-wr1-trace-1439/verified.json) | 17809547 | 13 s | Completed 0:0. Real candidate counts 16, 11, 21 at masses 2, 1.89, 2.1. Largest polished four-node residual <2.43e−55, largest absolute fifth cosine <4.0e−70 before the chiral perturbation. |

The continuation found no fifth cosine
in the physical interval along the sampled arcs. The projective
calculation located separate candidate branches. Four exact literal
points have two-chart interval certificates independent of both
searches. [Raw continuation](n5/data/uc29-c-wr1-branches-1438/results/follow.json) ·
[Raw projective candidates](n5/data/uc29-c-wr1-trace-1439/results/trace_kernel.json)

The optional generic-target production and its IAS smoke recipe
were left unlaunched. A local three-trial generic-target pilot has
a separate exact check. All submitted Team C jobs have finished.
[Pilot and original branch search](n5/search/README.md) ·
[Replay record](n5/verification.json)

From the repository root, run `python3 contrib/d7_clock_variants_20261129/n5/verify.py`
with NumPy and SciPy available. It recomputes the four exact point
certificates and guard boxes, finite conditioning checks, unmodified
calibration and three literal selection witnesses. It verifies the
source/input and output hashes in each retained IAS archive.
