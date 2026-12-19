# Middle covariances on the four-term qubit

**[Numerical, fixed open states.]** Use the [local
Gaussian test](WICK.md) and the [independent prediction
protocol](WICK_JOINT.md) for the nearest-neighbour
four-term qubit at $\delta=3/16,h=1.783$. This is
separate from the phase-1.53 model. The endpoint filters
are unchanged, the energy is measured on bonds and flux
and currents on sites. All errors below divide the
Frobenius norm of the residual by that of its target.
The measured two-point arrays are held fixed.

## 128 sites, even

[Separate least squares](combined_even128.txt) on the
three middle locations gives the following values.

| Filter degree | Condition | Energy error | Flux error | Pencil magnitudes |
|---|---:|---:|---:|---|
| 0 | 1425 | .01909 | .01723 | .0331, .3389 |
| 2 | 1381 | .02416 | .01759 | .0432, .3382 |
| 4 | 1334 | .10049 | .01890 | .0437, .3386 |

The energy form is positive definite throughout. Its
smallest eigenvalue is .260 on the primary filter.
The conditioning and strong filter dependence of the
slow pencil value warrant caution. In a separate test,
the [previous raw balanced strip fit](FOUR.md) predicts
the two new covariance arrays with 9.606% joint error,
whereas the reflection floor is only .000231%.

| Degree 0 transport input | Predicted flux error | Joint positive fit energy error | Joint positive fit flux error |
|---|---:|---:|---:|
| First derivative | .10699 | .05271 | .06150 |
| Five arrays | .11741 | .05322 | .05191 |

The [prediction errors](wick_joint_even128.txt) are
well above the synthetic control .01087. Even the joint
fit, using measured flux to choose four positive weights,
has substantially higher error than fitting the two forms
separately. These numbers use fixed transport matrices.
They leave open other matrices, corrections to the
two-point inputs and finite-size effects. No limiting
current count or Virasoro charge is inferred.

## 256 sites

Use the identical operators in both parity sectors.
The primary degree-zero measurements give the following.

| State | Condition | Separate energy | Separate flux | Pencil magnitudes | Held-out covariance error |
|---|---:|---:|---:|---|---:|
| [Even](combined_even256.txt) | 1023 | .00805 | .02904 | .0747, .3169 | .05687 |
| [Odd](combined_odd256.txt) | 952 | .00797 | .02828 | .0803, .3153 | .05888 |

The final column holds out both middle covariances
from the existing raw balanced three-channel fit.
The [cross-state test](wick_transfer.txt) transports
the two fitted forms without refitting to the opposite
parity, keeping the receiving covariances. Energy and
flux errors respectively are (.02619,.02933) going
from even to odd and (.02577,.02998) in reverse.
Transporting instead from 128 to 256 gives about 8.7%
energy and 4.0% flux error.

| Sector | Matrix source | Predicted flux | Joint positive energy | Joint positive flux |
|---|---|---:|---:|---:|
| [Even](wick_joint_even256.txt) | First derivative | .08246 | .04321 | .05208 |
| Even | Five arrays | .07614 | .04815 | .05320 |
| Even | Both parities | .07923 | .04178 | .04901 |
| [Odd](wick_joint_odd256.txt) | First derivative | .08414 | .04367 | .05206 |
| Odd | Five arrays | .07797 | .04817 | .05333 |
| Odd | Both parities | .07892 | .05119 | .05500 |

At filter degrees 2 and 4 the five-array predictions
miss flux by 7.8–8.1%. This is much larger than the
smoothing bias on the ideal strip control, which
decreases rapidly with degree. The figures test
specific fixed transports. The two covariances are
held fixed also in the positive refit.

## Checks and reproduction

Typhon job 18113311 completed in 17:46, exit 0:0,
using the [128 recipe](arms_even128.job.json) through the
[project wrapper](../../tools/typhon/README.md).
The source MPS and record hashes agree with both earlier
vertex runs. Schmidt entropies agree to $1.8\,10^{-14}$,
the internal two-sided cut error is below $6\,10^{-16}$,
and common endpoint means and correlations agree to
$1.5\,10^{-16}$. There was no state optimization.

Typhon jobs 18113326 and 18113331 used the [even](arms_even256.job.json)
and [odd](arms_odd256.job.json) recipes at 256 sites.
Both completed with exit 0:0, in 30:17 and 30:13.
The two earlier state and record hashes match in each
sector. Schmidt discrepancies are below $2.7\,10^{-14}$,
cut errors below $1.2\,10^{-15}$ and endpoint discrepancies
below $1.7\,10^{-16}$. The [even table](wick_even256.csv)
and [metadata](wick_even256.json), [odd table](wick_odd256.csv)
and [metadata](wick_odd256.json) follow the same format.

The [128 table](wick_even128.csv) and [metadata](wick_even128.json)
combine new [two-point measurements](arms_measure.py)
and earlier connected vertices. With [the dependencies](requirements.txt)
and one BLAS thread, run in this folder in about two seconds.

    python3 wick_four.py even128 even256 odd256
    python3 wick_joint.py even128 even256 odd256

For reconstruction only, add the flag `--combine`
to the [first script](wick_four.py) with the fetched
Typhon runs for the same label and date. It checks the
hashes, endpoint overlaps and agreement with the earlier
filtered vertex tables before analysis.

Codex GPT-6, 2026-12-19. No independent review.
Allowing the transport to change, the [seven-array
optimum](SEVEN.md) at 256 equals the separate flux
residual in each parity.
