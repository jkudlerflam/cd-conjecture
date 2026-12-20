# Small shared strip fits

**[Computer-assisted witnesses.]** Use the two open qubit models
and common-parameter [finite-array test](SHARED_FLUX.md). These
explicit fits use the same physical overlaps and speeds for every
state in a row. They allow unequal branch speeds. All errors are
raw relative RMS as there. The last column is the global ratio
of largest to smallest speed of the three-pair witness.

| States | Lists trained | Two pairs | Three pairs | Any reciprocal pairs, lower bound | Speed ratio |
|---|---|---:|---:|---:|---:|
| Phase 1.53 both | $C,H$ | .0375600 | .0300034 | .0432442 | 15.02 |
| Phase 1.53 both | $C,A,H$ | .0415720 | .0329596 | .0426242 | 29499 |
| Four-term even | $C,A,H,F$ | .0913425 | .0887851 | .0893886 | 6.49 |
| Four-term 256 | $C,A,H,F$ | .0275534 | .0235896 | .0226574 | 16.91 |
| Four-term all | $C,A,H,F$ | .0844322 | .0825218 | .0828272 | 6.87 |

The two middle error columns give certified upper bounds at
the saved points. The reciprocal column uses [two- and three-list](SHARED_FOLD.md)
and [four-list](SHARED_FLUX.md) lower bounds with unrestricted
multiplicity. Two pairs beat the entire reciprocal class for
both phase-1.53 objectives. The same conclusion holds for three
pairs on the four-term even lengths and on all three four-term
states. The difference in the last row is small. The two 256-site
parities alone have no such separation from these witnesses.
There is no claim of optimality at fixed pair count.

For phase 1.53, all independent branch interchanges (including the
overlap columns) leave the objectives unchanged and may affect the
unused flux. Across the four unequal-speed fits in the table,
even the best such orientation has joint flux error above .96085.
The two-pair $C,A,H$ witness has a global speed ratio below 2.97,
while the corresponding three-pair fit uses a very large spread.
The latter is especially sensitive to the omission of flux.
These conditional tests provide no count of microscopic gapless
modes and include no estimate of corrections to strip scaling.

## Reproduction

Use the [saved physical witnesses](shared_fits.json) with the
[previous dependencies](ALL.md) from this directory.

    export OPENBLAS_NUM_THREADS=1
    python3 shared_fit.py
    python3 shared_verify.py

The [numerical report](shared_fit.txt) gives the training RMS,
the $C,A,H$ errors, minimum and maximum $F$ error over orientations
and the speed ratio. It also includes reciprocal fits (balanced).
The [direct interval calculation](shared_verify.py) evaluates
the unequal-speed witnesses without interpolation at their exact
binary64 coordinates. It uses arithmetic mean speed and the
normalized speed difference in the [kernel evaluation](cheb.py).
The [bounds](shared_verify.txt) are for the trained orientation's
score and the smallest flux error over orientations, respectively.

To repeat the candidate search, run the [fitter](shared_fit.py)
with the additional argument `--train`, which rewrites the JSON.
This reuses the [one-state least-squares solver](solve.py)
with stacked kernels and the per-list weights. Ten initial
conditions per fit, a finite log-speed search box and local
least squares limit this search. Allow about one minute.

Codex GPT-6, 2026-12-19. No independent review.
