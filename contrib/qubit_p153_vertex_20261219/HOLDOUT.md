# Training on two entire channels and predicting the third

**[Numerical.]** Use the [four-term qubit strips](FOUR.md)
and train two real reciprocal pairs. Withhold one
whole observable. Each error below divides by the
norm of the withheld observable on the scored rows.
These are raw errors, without refitting any continuous
parameters on the missing channel.

| State | Predict energy | Predict flux after orientation | Predict covariance |
|---|---:|---:|---:|
| 128 even | .09207 | .11430 | .61129 |
| 256 even | .06247 | .05451 | .25561 |
| 256 odd | .07377 | .05682 | .27703 |

For energy the input is covariance and flux. For
covariance use just the two vertices, including
an initialization from energy alone. For flux use
covariance and energy and account for a discrete
ambiguity. Either pair may exchange its two branch
vectors without affecting training. Report all four
[full flux errors](holdout.txt) sorted. For the table
choose the signs from **one** four-by-four flux matrix
(the middle placement on all three axes), then score
the remaining 26. The two possible signs of the weaker
contribution can have similar errors.

The converse prediction of the covariance is poor.
At 256 sites the fitted slow speed rises to .07393
and .07962 from .05318 and .05524 in the three-channel
fits. The two-vertex training residuals are only .02261
and .02223. Thus agreement on both energy and flux
does not by itself give a stable slow weight on these
data. There is shared state and filter dependence
across the channels. These are model checks without
a statistical independence assumption.

## Identification with exact data

**[Proved conditional identities.]** Assume the
[reciprocal kernels](COMMON.md) separate the two
coefficient matrices in each diagonal channel and
both the symmetric and skew parts in flux. Take $r$
pairs. With the [moment conventions](ENDPOINTS.md)
write $A,B$ for the matrices of $u,w$ columns and
$V$ for the diagonal of positive speeds. Suppose
**both** matrices have full column rank $r$. Then
$$
 U_i=AV^i A^t,\qquad W_i=BV^i B^t,\qquad
 T_2=AV^2 B^t,\quad i\in\{0,1\}.
$$
With negative powers taken only on the positive
support, define $X_i=U_i^{-1/2}T_2 W_i^{-1/2}$.
For $j=1-i$,
$$
 U_j=U_i^{1/2}(X_iX_i^t)^{(j-i)/(4-2i)}U_i^{1/2},
 \quad
 W_j=W_i^{1/2}(X_i^tX_i)^{(j-i)/(4-2i)}W_i^{1/2}.
$$
Indeed $U_i^{-1/2}AV^{i/2}$ and its $W,B$ counterpart
are isometries. They give a thin singular decomposition
of $X_i$ with diagonal $V^{2-i}$, proving both formulas
also for repeated speeds. The inverse square root
needed when withholding covariance amplifies small
singular-value errors.

Conversely $U_0,U_1$ determine the columns of $A$
up to orthogonal rotations in equal-speed blocks,
by diagonalizing $U_0^{-1/2}U_1U_0^{-1/2}$ on the
support. The same holds independently for $B$. For
distinct speeds only the relative signs remain in
$T_2$. These are exactly the branch exchanges above.
This generalizes the [two-sign test](../qubit_energy_vertex_20261219/FLUX.md)
to unrestricted overlaps and rectangular supports.
The exact formulas explain identifiability. For noisy
data use the overdetermined strip fits directly.

## Reproduction

Run the following with NumPy and SciPy in this
directory in about five seconds on one CPU.

    OPENBLAS_NUM_THREADS=1 python3 identify.py
    OPENBLAS_NUM_THREADS=1 python3 holdout.py > holdout.txt

The [identity test](identify.py) covers ranks one
through four with distinct and repeated speeds to
relative error below $10^{-12}$. The [fit](holdout.py)
uses the same deterministic starts as the joint
solver with the omitted channel removed. It saves the
[15 witnesses](holdout.json) in physical coordinates.
The unit metric uses covariance to set the probe
scales and is therefore used only for predicting
the two vertices.

Codex GPT-6, 2026-12-19. No independent review.
