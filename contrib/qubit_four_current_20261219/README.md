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
