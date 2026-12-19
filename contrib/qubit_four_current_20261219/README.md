# A separated four-current test on qubits

**[Proved conditional criterion, analysis plan.]** The
[energy vertex](../qubit_energy_vertex_20261219/README.md)
reads two speeds under a free-current identification.
Test a different consequence of that identification
using four separated filters without an energy insertion.
Keep the same four-term uniform bulk Hamiltonian at
physical $d=2$,
$$
 H=\sum_i [(19X_iY_{i+1}+13Y_iX_{i+1})/32+Z_iZ_{i+1}]
                   -1.783\sum_i Z_i
$$
with the whole field included on every open-chain site.
Use the four site-centered probes $n,D_1,K_1,D_2$ of
[the current experiment](../qubit_current_moments_20261219/ops.py).
The constant $1/2$ in $n$ is dropped before centering.

## Hypothesis and diagnostics

Suppose the smoothed fields in the measured sector
are linear functions of jointly Gaussian abelian current
fluctuations, up to errors $o(L^{-k})$ in separated,
centered $k$-point functions for $k=2,3,4$. Require this
at the filtered macroscopic positions used below. Fixed
means and fixed zero modes are allowed. No common speed
or diagonal reflection matrix is needed. An average over
fluctuating zero modes, contamination by other fields,
or an inaccurate finite state can spoil this criterion.

Write $C_{ij}$ for the centered pair contractions and
$M$ for the centered four-point moment. Wick's identity
gives
$$
 W=C_{12}C_{34}+C_{13}C_{24}+C_{14}C_{23},\qquad
 M-W=o(L^{-4}).
$$
The centered three-point moments are $o(L^{-3})$.
These follow by taking the corresponding derivatives
of the Gaussian generating function and using the
assumed errors. Put $A$ equal to the sum of absolute
values of the three products. Report $(M-W)/A$ when
$A>0$. If each of the observed centered four- and
two-point entries changes by at most $\epsilon$ times
its magnitude to satisfy the identity exactly, then
$$
          |M-W|\le\epsilon(|M|+2A)+\epsilon^2 A .
$$
Indeed the two factors of each product change it by
at most $(2\epsilon+\epsilon^2)$ times its magnitude.
The positive root gives a necessary error, not a
statistical confidence interval. It treats a zero as
fixed. For identical probes at three windows also report
the absolute centered third moment divided by
$\sqrt{|C_{ij}C_{ik}C_{jk}|}$. These tests require
nonvanishing leading denominator signals to interpret
the large-length ratios.

## Grid fixed before reading the four-point measurements

At $L=128,256$ center each insertion in physical coordinates
$i+1/2$ on one of the following positions in units $L/32$:
$$
               (4,6),\quad (12,13),\quad (20,19),\quad(28,26).
$$
Choose one from each pair, giving 16 geometries. The first
choice on each side is the reference 0000. Use six
convolutions of a normalized box of width $L/32$ and
average the two adjacent site centers. All operator
supports are disjoint. Compare all four diagonal probe
choices and all six placements of two $n$ and two $K_1$
probes, the two fixed speed rays of
[the earlier test](../qubit_energy_vertex_20261219/RAYS.md).
Report the reference, extrema and median signed deviations,
the range of necessary errors, and the third-moment ranges
with all four triples per geometry. Odd numbers of
$K_1,D_2$ vanish in an antiunitary-invariant state.
Look at the even sector at both sizes and test sensitivity
to the other parity at 256 separately. Agreement cannot
by itself identify two propagating modes or a Virasoro
central charge.

## Contractions and reproduction

[Four windows](four.py) uses the existing read-only
checkpoint path and recorded finished tags. The outer
insertions are centered before advancing. For each
outer channel, including identity, the next filter
accumulates delayed X and Y insertions up to two sites
away. Reversing the sweep changes the signs of both
chiralities. Subtract the inner means before joining
the two halves at the middle cut. A zero index in the
result denotes insertion of the identity. This includes
all lower moments for the three pairings.

Run `python3 test_four.py` and `python3 test_wick.py` with
NumPy and SciPy here, a few seconds. The [direct test](test_four.py)
uses two random parity states at length 14 and checks
every table entry against explicit statevector actions.
[Errors](test_four.txt). The [Gaussian test](test_wick.py)
checks both filter grids and the recovery of an injected
15% error. [Output](test_wick.txt).

Use [the IAS driver](../../tools/typhon/README.md)
from the root with a fresh run and the
[128 even](even128.job.json), [256 even](even256.job.json)
or [256 odd](odd256.job.json) recipe. The named
checkpoints must be present on IAS. Fetch the compact
observable and run `python3 analyse.py FILE_four.npz`
here with NumPy, under one second per file.
[Analysis](analyse.py). Codex GPT-6, 2026-12-19.
No independent review.

## Even 128

**[Numerical.]** Run `cd-wick-even128-20261219a`, Slurm
18108119, completed with exit 0:0 in 12m06s on four CPUs.
The [output](even128.txt) includes errors and both hashes.
The [exporter](moments.py) checks the latter against the
[earlier pair data](../qubit_pair_matrix_20261219/README.md)
and requires an exact round trip of the measured diagnostics.
Run `python3 moments.py even128.csv` on the
[432 centered moments](even128.csv) here, under one second
with NumPy. Indices zero are identity, 1–4 follow the
probe order at the first location, 5–8 at the second.
The CSV includes even the small mixed $n,K_1$ pairs.
The maximum forbidden entry in the full tensor can exceed
that on these selected entries. To regenerate, supply the
fetched NPZ path before the CSV path.

Over the sixteen geometries the absolute four-point
discrepancies in units of $A$ are at most 1.13% for $n$
and 0.77% for $K_1$. The signs are consistently positive
for $D_1$ (2.78–6.16%) and negative for $D_2$
(2.57–3.53% in magnitude, rounded outward). The two mixed
orders with adjacent $n$ at one edge have discrepancies
below 0.25%. In contrast $K_1,n,n,K_1$ has negative
discrepancy on every geometry and reaches 12.18% in
magnitude, requiring a correction of at least 4.16% in
some centered entry on the worst geometry. Its reference
Wick signal is only $4.30\,10^{-10}$ compared with
$1.88\,10^{-8}$ for $n,n,K_1,K_1$.
The normalized third moments reach 0.115 and 0.257
for $n,D_1$. The two odd probes stay below $7\,10^{-7}$.
These are checks on the one saved finite state, with no
bound on physical truncation errors.

## Both parities at 256

**[Numerical.]** The two registered eight-CPU runs
completed on Typhon with exit 0:0. Both source and record
hashes match the [previous moments](../qubit_pair_matrix_20261219/README.md).
The two entropy checks and internal identity and centering
checks have errors below $4.5\,10^{-14}$. Reproduce the
diagnostics as at 128 with each linked CSV. Each contains
432 entries and reproduces the measured tables exactly.
The full tensors also checked the largest forbidden entries,
below $6.7\,10^{-13}$ in both cases.

| Parity | Run | Slurm | Time | Results |
|---|---|---:|---:|---|
| Even | `cd-wick-even256-20261219a` | 18108126 | 44m44s | [log](even256.txt) · [CSV](even256.csv) |
| Odd | `cd-wick-odd256-20261219a` | 18108127 | 44m02s | [log](odd256.txt) · [CSV](odd256.csv) |

Maximum absolute discrepancy as a percentage of $A$ over
the sixteen geometries, rounded to the nearest 0.01
percentage point. Write $K=K_1$ in the mixed rows.

| Ordering | Even 128 | Even 256 | Odd 256 |
|---|---:|---:|---:|
| $n$ only | 1.13 | 1.09 | 0.35 |
| $D_1$ only | 6.15 | 0.69 | 0.27 |
| $K_1$ only | 0.76 | 0.29 | 0.28 |
| $D_2$ only | 3.52 | 1.02 | 0.96 |
| $nnKK$ | 0.24 | 0.15 | 0.12 |
| $nKnK$ | 3.20 | 6.92 | 7.20 |
| $nKKn$ | 1.21 | 1.65 | 1.46 |
| $KnnK$ | 12.17 | 10.55 | 9.84 |
| $KnKn$ | 3.21 | 6.92 | 7.22 |
| $KKnn$ | 0.24 | 0.15 | 0.12 |

At 256 both alternating arrangements have **positive**
discrepancy at every geometry in both sectors. Both
arrangements with the two identical central probes have
negative discrepancies throughout. The largest relative
failure still occurs with $K$ at the outer two locations,
where the 0000 Wick signal is only $2.10\,10^{-11}$ even
and $2.19\,10^{-11}$ odd. The corresponding worst-geometry
necessary centered-entry errors exceed 3.60% and 3.35%.
These are appreciable sensitivity to mixed operator content
even though every repeated-probe discrepancy is below
1.1% at 256. The magnitudes of all repeated-probe
maxima fall from even 128 to even 256, while the
alternating maxima more than double.

The normalized third-moment maxima for $n,D_1$ drop
to $0.0793,0.0372$ even and $0.0582,0.0166$ odd at
256 (upper rounding). The odd probes remain below
$2.3\,10^{-7}$. A decrease on two even sizes and
a parity comparison at just the larger size do not
establish asymptotic Gaussianity. The states are saved
finite-bond-dimension open-chain approximations. Actual
convergence and off-window corrections remain unbounded.

A [follow-up using all four probes](FACTOR.md) fits
the entire mixed arrays, including an option to
let the pair vectors vary freely. It tests whether
the measured four-point functions can factor at all.
