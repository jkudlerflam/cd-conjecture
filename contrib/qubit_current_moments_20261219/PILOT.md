# First transport test on the four-term qubit chain

**[Numerical]** Use the [physical operators](README.md) on the
open four-term state at $L=128$, even parity, $\chi=1024$.
[Job recipe](four128.job.json), IAS name
`cd-current-four128-20261219a`, allocation 18107274,
completed in 19m54s with exit 0:0. The Schmidt check agreed to
$1.71\,10^{-14}$ and the maximum of the internal contractions'
imaginary parts and left/right mean deviations was below
$2.48\,10^{-15}$. The [compact file](data/four_L128_P0_rand7000.npz)
contains means, connected real matrices, zero-based anchors
and metadata. Storage outside measured rows is zero. The
[analysis](analyse.py) checks tensor and record hashes against
the earlier [pair measurement](../qubit_pair_matrix_20261219/README.md)
and compares the overlapping density and chirality rows and means,
including the one-site offset between starts and centres of
$D_2$. Maximum absolute difference $4.04\,10^{-15}$.
The largest forbidden antiunitary block entry is $2.23\,10^{-10}$.

## A sensitivity failure and a second analysis

The original [open benchmark](OPEN.md) averages four anchors
at fixed separation **before** taking the inverse derivative
matrix. At $r=36,w=9$ the larger magnitude from $T$ is 0.301
at the quarter anchors Q and 0.317 at the three-eighths
anchors T. However the smaller pair is imaginary at Q and
real with magnitude 0.027 at T. Both squared-speed estimates
$S$ have a negative eigenvalue. The uniform bulk $M_0$ even
has a negative eigenvalue at Q. These failures preclude
extracting a reliable second velocity this way.

After observing this problem, retain all four left positions
as **separate equations**. Take the four consecutive anchors
starting at $L/4$ (Q), the four starting at $3L/8$ (T),
or both groups (A). At a fixed window stack the matrices for
the indicated training anchors vertically. Use unweighted
least squares to fit the same real $4\times4$ right operator
$T$ on all these rows,
$$
                    (W C_{OO}')T\simeq -W C_{OD}.
$$
No antiunitary projection, eigenvalue constraint or second time
derivative is used for this fit. The prime is a right-coordinate
derivative. Test that matrix by predicting the second moment
on the **other** four anchors (on all eight in case A).
Set $U=W C_{OO}''$ and $Y=-W C_{DD}$ on the test set.
Report the two relative Frobenius errors
$$
          \frac{\|UT^2-Y\|}{\|Y\|},\qquad
            \min_{s\ge0}\frac{\|s U-Y\|}{\|Y\|}.
$$
The latter allows the one-speed wave equation its best scalar
on the test rows themselves. This tests the wave equation for
the measured probes. For example, unrelated operators in a
row, crossover, or errors in differentiating can spoil a common
speed even in a single-sector infrared theory.

## Pilot results

| $r,w$ | Train | Smaller magnitude | Larger magnitude | Matrix error | Best scalar error |
|---|---|---:|---:|---:|---:|
| 28,7 | Q | .0699 | .3145 | .112 | .505 |
| 28,7 | T | .0426 | .3149 | .113 | .510 |
| 36,9 | Q | .0704 | .3074 | .082 | .518 |
| 36,9 | T | .0469 | .3081 | .085 | .519 |
| 40,9 | Q | .0699 | .3051 | .074 | .497 |
| 40,9 | T | .0484 | .3050 | .071 | .498 |

At $r=22,w=5$ even the stacked fit gives an imaginary smaller
pair. The larger fitted magnitude agrees across training
positions within 0.001 from $r=28$ through 40 for the tested
windows. The smaller one is much more sensitive. The improvement
on the second moment is an empirical reason to test a matrix
transport equation on larger systems. There are no independent
error bars from this single MPS, the windows overlap strongly
and the second analysis is exploratory. Neither an asymptotic
velocity nor a second abelian sound mode has been established.

Run `python3 analyse.py data/four_L128_P0_rand7000.npz`
here with NumPy, under one second, to reproduce [all rows](pilot.txt).
The last two columns give the relative stationarity defect of
the stacked rows and the largest deviation from opposite
eigenvalue pairing. A suffix i marks an imaginary estimate.
For the two $L=256$ parities keep these tests and also use
$(r,w)=(48,11),(56,13),(64,15),(72,17),(80,17),(88,19)$,
fixed here before examining those matrices. Compare both equal
absolute separations and equal fractions of the open length.
Codex (GPT-6), 2026-12-19. No independent review.
