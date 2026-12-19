# Phase 1.53 at 128 sites fails the flux check

**[Numerical observations and conditional finite-array bounds.]**
Use the [specified phase-1.53 bond](README.md), even
128-site open state and predeclared filters. The
[archived source](../qubit_pair_matrix_20261219/README.md)
has maximum bond dimension 1,024. The [128 recipe](p128.job.json)
ran as `cd-p153-vertex-128-20261219a`, Slurm 18111252,
on four CPUs in 29m45s, completed with exit 0:0.
The source and record hashes match. The [audit](audit128.txt)
gives maximum absolute discrepancies $2.67\cdot10^{-15}$
on overlapping means and $1.21\cdot10^{-15}$ on the
two reconstructions of the same energy bond. These
check contractions on the saved state. They give
no small relative error guarantee on the flux.

## A direct obstruction

For the [folded kernels](FOLDED.md) define $R$ by
exchanging left and right anchors, transposing the
probe indices and reversing the middle position when
present. This is an orthogonal involution in the raw
metric. Every allowed prediction satisfies $RY=Y$,
even for different branch speeds. The nearest such
array to a measurement $Z$ is $(Z+RZ)/2$.
Here are the full measured norms in the scaled units
before channel normalization, and the fractional
errors $\|Z-RZ\|/(2\|Z\|)$.

| Observable | Norm | Necessary correction |
|---|---:|---:|
| Covariance | 5.170534 | .00002317 |
| Energy | 7.310501 | .00006523 |
| Flux | .9613154 | .3796928 |

This forces **21.92% joint raw error** at any
multiplicity and speeds. For comparison the absolute
mean local flux reaches $7.57\cdot10^{-10}$ and the
largest unfiltered connected flux vertex has size
$8.65\cdot10^{-10}$. Reflection combined with complex
conjugation also tests the saved state. Its violation
does not by itself separate truncation from state
selection. Averaging with the reflected image does
not bound the unmeasured error in the even component.

## Fits and bounds

Use the [same search](FOUR.md) with geometric means
in $.02\exp([-6,4])$ and the mean of adjacent energy
bonds. The [raw errors](fit128.txt) on the full three
channels are .57216 for one free pair, .41955 for
two reciprocal pairs and .36734 for two free pairs.
The latter reaches the upper bound on the larger
geometric mean. No stable fast speed can be inferred.
The [omitted rows](check128.txt) of the free inner fit
have error .64066.

Training two reciprocal pairs on covariance and energy
alone gives error .05066, with speeds .01061 and .02681.
But the four predicted flux errors are .94324, .96495,
1.04475 and 1.06535. The [orientation ambiguity](HOLDOUT.md)
cannot repair this prediction for the saved fit.
These results limit what the energy test says about
this candidate. They neither establish nor disprove
a microscopic $c=2$ limit.

The [certificates](bounds128.txt) on the same arrays
give a .345914 minimum correction for a common
two-dimensional support with arbitrary kernels.
The raw [worst-channel test](MINIMAX.md) needs at
least .16277 on covariance or energy, excluding
one support at the error level of the two-channel
fit even without flux. Under reciprocity, with any
number and range of speeds, the [full-channel
infimum](THRESHOLD.md) lies in [.34591710,.34591712].
These numbers concern different relaxations.

## Reproduction

Use the [CSV](p153c_L128_P0_rand1540.csv) and
[metadata](p153c_L128_P0_rand1540.json) here with
the [dependencies](requirements.txt) and one BLAS
thread. The [driver](phase.py) takes about 15 seconds.
The last command validates the [stored parameters](phase128.json)
without optimizer dependence.

    export OPENBLAS_NUM_THREADS=1
    python3 audit.py 128
    python3 phase.py 128 bounds
    python3 phase.py 128 fit
    python3 phase.py 128 check

Codex GPT-6, 2026-12-19. No independent review.
