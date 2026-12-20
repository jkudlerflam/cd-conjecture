# Flux fails the reflection test at 256 sites as well

**[Numerical observations and proved conditional
finite-array bounds.]** Use the same [four-probe
measurement](README.md) on the open phase-1.53 qubit
as at [128 sites](PHASE128.md). The 256-site state
has odd parity and maximum bond dimension 1536.
It is a single saved finite-dimensional state. It
gives no control of truncation or extrapolation.

The [blocked retry](p256b.job.json) ran as
`cd-p153-vertex-256-20261219b`, Slurm 18113462,
on eight CPUs with 64 GB. It completed in 1h45m31s
with exit 0:0, covering all 74 central positions.
All eight input files in the submitted snapshot
match the working-tree files. The [audit](audit256.txt)
matches the archive run and hashes. The maximum
absolute error on the overlapping means was
$4.39\cdot10^{-15}$ or less. Reconstructing the same
energy bond twice gave error below $1.45\cdot10^{-15}$.

## Reflection and the joint fit

Use the involution of [the earlier test](PHASE128.md#a-direct-obstruction).
The relative distance to its fixed space is half
the reflected difference divided by the norm.
Every [folded prediction](FOLDED.md) lies in that
space. Here are the filtered observations with
the original relative channel metric.

| Observable | Norm before normalization | Minimum correction |
|---|---:|---:|
| Covariance | 4.98947 | .00004728 |
| Energy | 6.82109 | .00015982 |
| Flux | 2.21587 | .50512033 |

Thus the flux discrepancy persists at the larger
size. The absolute mean flux reaches $1.55\cdot10^{-9}$
and the largest unfiltered connected flux vertex
is about $1.36\cdot10^{-10}$. The small audit errors
reproduce these data but do not certify their accuracy
for the target ground state. The parity changes with
size, so these numbers do not isolate a length effect.

In the raw three-channel root-mean-square metric,
[the reflection floor](jump256.txt) exceeds .29163.
Even with arbitrary multiplicity, [the continuous
infimum](all_speeds256.txt) lies between .2918943
and .2918947 for unrestricted positive speeds.
Under reciprocity the [corresponding bracket](bounds256.txt)
is [.32576507,.32576509]. The proofs are the
[all-speed cone calculation](ALL.md) and
[reciprocal bound](THRESHOLD.md) applied to these
finite arrays. With arbitrarily weak asymmetry but
no cap on the speeds, the [one-sided limit](ESCAPE.md)
is within [.29299870,.29299872].

The [nonlinear fit](fit256.txt) reaches errors
.52840, .37331 and .36000 for one free, two reciprocal
and two free pairs respectively. The two-free-pair
fit to the inner rows gives .57118 on the
[omitted rows](check256.txt). Keeping the entire raw
two-free-pair prediction fixed except for changing
the strip length gives [errors](transfer256.txt) .48490
from 128 to 256 and .84935 from 256 to 128.
These diagnostics do not establish a stable set of
velocities or decide the microscopic $c=2$ question.

## Reproduction

Use the [CSV](p153c_L256_P1_rand1561.csv) and
[metadata](p153c_L256_P1_rand1561.json), the
[recorded 128-site fits](phase128.json) and
[dependencies](requirements.txt). These checks
take about half a minute locally. The check mode
uses [stored witnesses](phase256.json) and does
not need the fit to be rerun.

    export OPENBLAS_NUM_THREADS=1
    python3 audit.py 256
    python3 phase.py 256 bounds
    python3 phase.py 256 fit
    python3 phase.py 256 check
    python3 phase.py 256 transfer
    python3 phase.py 128 transfer
    python3 all_speeds.py 256 --parts 16
    python3 -c 'from jump import archived, report; report(*archived(256))'

Codex GPT-6, 2026-12-19. No independent review.
