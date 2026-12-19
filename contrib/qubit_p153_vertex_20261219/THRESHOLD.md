# How slow and how fast must a reciprocal pair be?

**[Proved bounds on the arrays, conditional physics.]**
Take the [four-term qubit](FOUR.md), the [raw metric](FOLDED.md)
on all three channels, any finite number of reciprocal
independent pairs and arbitrary real probe overlaps.
The following are one-sided necessities for **any**
solution within the stated relative correction budget.
Here $v_{\min},v_{\max}$ count pairs visible to the probes.
The last two columns give strict bounds rounded outwards.

| State | Budget | $v_{\min}<$ | $v_{\max}>$ |
|---|---:|---:|---:|
| 128 even | 5% | .06917 | .31150 |
| 128 even | 10% | .09793 | .25338 |
| 256 even | 3% | .07284 | .29025 |
| 256 even | 5% | .08616 | .27082 |
| 256 even | 10% | .11293 | .23679 |
| 256 odd | 3% | .07454 | .28840 |
| 256 odd | 5% | .08740 | .26880 |
| 256 odd | 10% | .11346 | .23458 |

In each case there is a [two-pair witness](FOUR.md)
within the budget. The inequalities independently bound
the two extremes and need not be jointly attainable.
With the unit metric the 256-site 5% bounds become
$(.10266,.27652)$ and $(.10439,.27547)$.
The [full brackets](threshold.txt) locate each separate
threshold to $10^{-5}$ in physical speed, including
the feasible side. The budgets are illustrative,
without claiming independent control of lattice,
filter, truncation or field-identification errors.

## Irreducible error

Even with no speed constraints or multiplicity limit
the infimum relative error is positive.

| State | Raw infimum | Unit infimum |
|---|---:|---:|
| 128 even | .043391 | .046262 |
| 256 even | .017877 | .026042 |
| 256 odd | .017749 | .026370 |

Thus the two-pair raw fits at 256 are within .003
in absolute joint error of anything in the class.
The infimum allows sequences with arbitrarily fast
and arbitrarily slow pairs. Raw and unit are different
weightings of the same measurements.

## Certificate

Use the [endpoint theorem](ENDPOINTS.md) twice. For
a ceiling $b$ project onto the sum of the zero and
$b$ images. For a floor $a$ use only the covariance
and energy parts of the speed-$a$ image, plus the
energy-only image with design $E$. Add the independent
squared error in flux from the two [orthogonal
projections](COMMON.md) before dividing by three.
For the unconstrained infimum set $a=0$.

For each projection a small convex quadratic problem
over at most two real eight-by-eight positive matrices
proposes witnesses. Represent a primal matrix as
$LL^t$ using the returned factor as an exact dyadic
matrix. Its computed error gives an upper bound.
For a lower bound start from the observed list minus
this prediction. Subtract a small multiple of a list
of identity matrices on active covariance and energy
rows until the negative of each adjoint is strictly
positive definite by Sylvester's criterion. Call the
result $R$. It has positive pairing with the observed
list $Y$ on these channels. The squared distance is
at least $\langle R,Y\rangle^2/\|R\|^2$. The two
bounds use no optimality, convergence or error estimate
from the optimizer. Comparisons at each trial endpoint
are made in 192-bit real balls on the [specified
arrays and filters](COMMON.md#audit).

The achievable residual is monotone as a half-line
expands. A floating-point root search proposes two
adjacent rational endpoints. Both inequalities are
then verified, a strict upper bound below budget on
one side and a strict lower bound above budget on the
other. Even when a witness uses the closure, strict
slack permits a sufficiently close finite positive
speed realization by the endpoint construction.

Run `OPENBLAS_NUM_THREADS=1 python3 threshold.py`
in this directory with the [dependencies](requirements.txt)
in about five seconds on one CPU. The [threshold
search](threshold.py) calls the [primal and dual
checker](band.py). Inputs and normalization are shared
with the [common-speed test](COMMON.md).

Codex GPT-6, 2026-12-19. No independent review.
