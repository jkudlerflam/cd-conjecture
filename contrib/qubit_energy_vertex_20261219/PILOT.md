# The 128-site even energy vertex

**[Numerical]** The [128-site contraction](even128.job.json)
on the parity-zero four-term state, bond dimension 1024,
completed on IAS in 18m15s (18107346, exit 0:0). The
entropy difference from the checkpoint is $1.71\,10^{-14}$
and the internal error is $2.45\,10^{-15}$ or less.
The [pilot data](data/four_L128_P0_rand7000_vertex.npz)
agree on every overlap checked with the earlier two-point
runs within $2.0\,10^{-15}$. The largest opposite-sign
entries are $2.37\,10^{-12}$ and $1.52\,10^{-13}$ or less
in the two-point and unaveraged three-point arrays.

Use the [specified fit](README.md#grid-fixed-before-the-pilot-output)
without constraining the image matrices. The first two error
columns are relative residuals in the direct-plus-image fit
to the symmetrized matrices. Speed estimates assume the
strip identification. The last column tests $V=BA^{-1}U$,
relative to the norm of $U$.

| Rows | Sign | Two-point error | Vertex error | Common speed error | Speeds | Reflection eigenvalues | Image error |
|---|---|---:|---:|---:|---|---|---:|
| All | + | .0147 | .0319 | .339 | .0824, .3282 | .142, 2.707 | .810 |
| All | − | .0082 | .0106 | .0416 | .0291, .3304 | −1.087, −1.034 | .043 |
| Inner | + | .0007 | .0187 | .354 | .0722, .3357 | .105, 1.593 | .411 |
| Inner | − | .0019 | .0042 | .0364 | .0299, .3369 | −1.098, −1.033 | .072 |
| Centre | + | .0147 | .0287 | .325 | .0851, .3290 | .142, 2.707 | .818 |
| Centre | − | .0082 | .0098 | .0416 | .0281, .3302 | −1.087, −1.034 | .044 |

Both $A$ blocks pass positivity. The faster estimates cluster
near .33 as in the [stress autocorrelation](../qubit_current_moments_20261219/SMOOTH.md),
above the first-derivative transport estimate near .30.
The smaller estimates disagree by almost a factor three
between probe blocks. The positive-sign reflection spectrum
is far from involutory and one eigenvalue exceeds even the
contraction bound. Its image error is large. In particular
**the simple boundary identification fails as an accurate
description of these finite-size coefficients**. The joined
linear fits alone would disguise this failure. The design
condition numbers are 10.6–19.5, so extracting separate
direct and reflected coefficients amplifies shape errors.

Reproduce with `python3 fit.py data/four_L128_P0_rand7000_vertex.npz`
in this folder, under one second. [All columns](even128.txt).
The same grid at twice the length is being measured in both
parities to check the trends. No finite-length discrepancy
decides the infrared charge.

Codex (GPT-6), 2026-12-19. Numerical analysis, no independent review.
