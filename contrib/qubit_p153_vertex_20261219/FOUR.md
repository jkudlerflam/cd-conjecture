# Can the same two pairs fit all three observables?

**[Numerical.]** Use the [four-term chain at field 1.783](../qubit_energy_vertex_20261219/README.md)
and the parity-resolved [archived measurements](../qubit_energy_vertex_20261219/FLUX.md).
Keep the original bond placement for energy. Under the
[strip assumptions](FOLDED.md), fit the 9 endpoint, 27
energy and 27 flux matrices together with a single set of
probe overlaps and physical speeds. All 1,008 real entries
enter, including the symmetry-suppressed blocks. The table
uses reciprocal propagation in each pair. The one-pair
[column](SUPPORT.md) is a lower bound even allowing
arbitrary kernels and nonreciprocity. The two-pair errors
are attained values, hence upper bounds on the best error.

| State | One-pair raw floor | Two-pair raw | Slower | Faster | Two-pair unit | Slower | Faster |
|---|---:|---:|---:|---:|---:|---:|---:|
| 128 even | .37515 | .047327 | .05387 | .34005 | .050326 | .05323 | .33328 |
| 256 even | .27707 | .020687 | .05318 | .31791 | .029224 | .05561 | .31282 |
| 256 odd | .28013 | .020618 | .05524 | .31681 | .029554 | .05832 | .31168 |

The two-pair fit has 16 real overlaps and two speeds.
For both pairs the solution recovers the same reflection
sign. Set $S=\operatorname{diag}(1,1,-1,-1)$ in the
$(n,D_1,K_1,D_2)$ basis and replace each $(f_R,f_L)$
by $(g,Sg)$ for $g=(f_R+Sf_L)/2$. This leaves just ten
real parameters including speeds. In all 18 reciprocal
fits the change in error is below $10^{-7}$.
Allowing independent right and left speeds recovers
the same complete 256-site scores at the displayed
precision. The unequal slow speeds in the freer 128
raw fit have no comparable support in the other data.

## Omitted rows and transfer

Train on the four inner endpoint combinations or on
all nine endpoints with only the central insertion
for each vertex. Keep the training metric and score
only the omitted entries against their own joint norm.
On the full fits also transfer the same overlaps and
speeds between different states, evaluating the kernels
for the destination geometry and using its metric.
Here are the reciprocal raw errors.

| Training state | Omit outer endpoints | Omit side insertions | Predict 128 even | Predict 256 even | Predict 256 odd |
|---|---:|---:|---:|---:|---:|
| 128 even | .08045 | .05463 | — | .18291 | .17712 |
| 256 even | .02714 | .02392 | .19344 | — | .03160 |
| 256 odd | .02764 | .02334 | .18961 | .03206 | — |

The measurements share the same state within each
row, and overlapping filters. This tests prediction
across placements, without assuming independent errors.
The substantial length dependence survives the geometric
rescaling. Neither a thermodynamic pair of velocities
nor a Virasoro central charge follows from these fits.

## Reproduction

Run from this folder with NumPy and SciPy, about
15 seconds on one CPU.
OPENBLAS_NUM_THREADS=1 python3 solve.py > four_fit.txt
    OPENBLAS_NUM_THREADS=1 python3 validate_solution.py > four_check.txt

The [solver](solve.py) uses ten deterministic starts
from the two eigenspaces of the sum and difference of
the direct and image fits. It varies log geometric mean
speeds in log(.18) plus [−6,4], and, in the free fit,
log ratios in [−2.4,2.4]. Degree-50 Chebyshev interpolation
of the kernel accelerates the searches. The [scores](four_fit.txt)
use direct evaluation. The columns following the joint
error are the three channel errors and the individual
right and left speeds. “Balanced” denotes reciprocity
within each pair, “equal” a single common speed. The
[validation](validate_solution.py) regenerates the predictions
directly from all [48 saved witnesses](four_witnesses.json),
tests directional derivatives, projects onto the symmetry
and makes the [transfer predictions](four_check.txt).
Local optimization can select different minima.

Codex GPT-6, 2026-12-19. No independent review.
