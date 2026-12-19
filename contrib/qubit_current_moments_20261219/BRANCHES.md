# Separating the two putative propagation speeds

**[Numerical, exploratory.]** The [256-site errors](L256.md)
are small in a joint matrix norm. A direct check shows that
this accuracy **does not extend to the slow directions**.
The [two-filter pilot](SMOOTH.md) improves the first-moment
prediction for these directions, but its second moment still
has large relative errors. This qualifies the interpretation
of the earlier aggregate tests.

## Definition

Use the same Q, T or A training rows and the same test rows
as in the [stacked fit](PILOT.md), with one left position
per group for a preaveraged scan. On the test rows write
$$
 A=C_{OO}',\quad B=-C_{OD},\quad U=C_{OO}'',\quad Y=-C_{DD}
$$
with the same spatial averages as in the fit. Let $T$ be
the matrix fitted to the training first moment. Sort its
eigenvalues by magnitude and group the two smaller and two
larger. For either pair take an orthonormal basis $Q$ of
the span of its right eigenvectors. Matrix columns correspond
to the **right** insertion. Thus the relevant relative errors
on that pair are
$$
 e_1=\frac{\|(AT-B)Q\|}{\|BQ\|},\qquad
 e_2=\frac{\|(UT^2-Y)Q\|}{\|YQ\|}.
$$
The denominators are the measured signals. The subspaces
need not be mutually orthogonal. Also report the signed
least-squares scalar $\operatorname{Re}\langle UQ,YQ\rangle/
\|UQ\|^2$ and the fraction $\|YQ\|/\|Y\|$. For a second
check restrict **both** insertions to these combinations,
replacing each block $A,B,U,Y,T$ by $Q^* (\cdot) Q$.
Finally replace just the two smaller eigenvalues of $T$ by
zero without refitting, keeping its full eigenbasis. This
last diagnostic is neither a fit of a physical single-mode
theory nor the scalar comparison of the pilot. A vanishing
speed is allowed in this diagnostic alone.

## Results

One-sided window, even $L=256$, $r=88,w=19$:

| Train | Slow $e_1$ | Slow $e_2$ | Fast $e_1$ | Fast $e_2$ | Full $e_2$ | Remove slow pair |
|---|---:|---:|---:|---:|---:|---:|
| Q | .588 | .936 | .0129 | .0277 | .0411 | .0447 |
| T | .498 | 1.126 | .0094 | .0283 | .0353 | .0343 |
| A | .475 | 1.025 | .0092 | .0270 | .0395 | .0399 |

On each held-out set $\|YQ_{\rm slow}\|/\|Y\|$ is below
.036. The signed slow least-squares values are .00373 and
$-.00094$ in Q and T training order, against predicted
squares .00401 and .00294. The larger branch passes the
second check to about 3%. Restricting both insertions to
the slow combinations still gives second errors .952 and
1.122. The poor result is visible even on all eight rows
together.

Two-sided window, even $L=128$, width 7, **combined**
training positions. Use the same positions for testing:

| $r$ | Slow $e_1$ | Slow $e_2$ | Both insertions slow $e_2$ | Full $e_2$ | Remove slow pair |
|---:|---:|---:|---:|---:|---:|
| 44 | .019 | 1.179 | .536 | .047 | .046 |
| 48 | .011 | .935 | .484 | .040 | .038 |
| 52 | .016 | .713 | .391 | .033 | .034 |
| 56 | .052 | .876 | .560 | .058 | .050 |

The first moment can recover nearly the same small velocity
from both filtered positions. Even here, removing that pair
sometimes improves the aggregate second-moment error. With
both probes restricted the fitted squared speeds .00216–.00246
are positive but below the first-moment .00324–.00350.
A lattice correction small compared to the full signal may
be of order the entire slow signal. The data cannot decide
whether the mismatch vanishes at longer distances.

## Reproduce

From this directory run the following with NumPy, about
one second. The [analysis](branches.py) includes a synthetic
test with a nonorthogonal eigenbasis, checking the exact
signed scalar, moment residuals and sensitivity to dropping
the pair. [Output including all tested windows](branches.txt).

```sh
python3 branches.py data/four_L128_P0_rand7000.npz data/four_L256_P0_rand7100.npz smooth/four_L128_P0_rand7000_smooth.npz
```

Analysis by Codex (GPT-6), 2026-12-19,
after observing the aggregate fits. No independent review.

## Odd parity on 256 sites

The [one-sided replication](L256.md) at the same $r=88,w=19$
gives the following [branch test](odd_branches.txt).
Run `python3 branches.py data/four_L256_P1_rand7101.npz`.

| Train | Slow $e_1$ | Slow $e_2$ | Fast $e_1$ | Fast $e_2$ | Full $e_2$ | Remove slow pair |
|---|---:|---:|---:|---:|---:|---:|
| Q | .618 | .925 | .0129 | .0289 | .0409 | .0450 |
| T | .495 | 1.126 | .0094 | .0290 | .0355 | .0348 |
| A | .486 | 1.018 | .0092 | .0280 | .0394 | .0403 |

The slow signed squares on the two test groups are .00387 and
$-.00060$. Their sign discrepancy and the sensitivity to
dropping the slow pair both reproduce the even-sector pattern.

## Two-sided odd replication, 256 sites

The [filtered test](SMOOTH.md) at width 11 gives the
following [branch errors](smooth_odd_branches.txt) with
combined training, compared to the 128-site table above.

| $r$ | Slow $e_1$ | Slow $e_2$ | Both insertions slow $e_2$ | Full $e_2$ | Remove slow pair |
|---:|---:|---:|---:|---:|---:|
| 72 | .0042 | .577 | .322 | .0154 | .0267 |
| 80 | .0055 | .499 | .316 | .0192 | .0286 |
| 88 | .0074 | .420 | .289 | .0358 | .0389 |
| 96 | .0092 | .316 | .228 | .0531 | .0536 |
| 104 | .0097 | .220 | .143 | .0589 | .0608 |
| 112 | .0079 | .158 | .071 | .0460 | .0536 |

At 112, fitting only Q or only T and testing on the
other position gives slow second errors .112 and .199
respectively. Restricting both probes improves these to
.0735 and .0687. The combined projected square .003257
is close to .003463 from the first moment. At 72 the
same test misses by 32%. The even-parity test below also
shows improvement at the last separation.

## Two-sided even replication, 256 sites

Here are the [same rows for even parity](smooth_even_branches.txt),
both training groups combined at width 11.

| $r$ | Slow $e_1$ | Slow $e_2$ | Both insertions slow $e_2$ | Full $e_2$ | Remove slow pair |
|---:|---:|---:|---:|---:|---:|
| 72 | .0042 | .655 | .357 | .0158 | .0258 |
| 80 | .0053 | .553 | .341 | .0188 | .0273 |
| 88 | .0074 | .456 | .306 | .0346 | .0370 |
| 96 | .0099 | .342 | .241 | .0517 | .0516 |
| 104 | .0109 | .245 | .158 | .0581 | .0593 |
| 112 | .0094 | .184 | .090 | .0461 | .0527 |

At the longest distance both-insertion errors on the held-out
groups are .0927 and .0861, against .0735 and .0687 in odd
parity. At fixed fraction $r/L=7/16$ the even-sector combined
error falls from .560 to .090 between 128 and 256 sites with
the two widest filters. At $r/L=11/32$ the change is .536 to
.306. The widths and chain lengths change together. These
results strengthen the evidence for a slow signal, with
remaining distance and filter dependence.
