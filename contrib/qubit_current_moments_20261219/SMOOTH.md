# Two-sided measurements on the four-term qubit chain

## 128-site pilot

**[Numerical.]** Use the [two-filter protocol](STRESS.md) on
the [same even state](PILOT.md) with bond dimension 1024.
IAS job `cd-current-four128s-20261219a` (18107306)
completed in 33m26s with exit 0:0. The entropy check was
$1.71\,10^{-14}$ and the internal imaginary/mean check at
most $1.34\,10^{-14}$. The analysis compared source tensor
and record hashes to the unfiltered scan. The right means
agree exactly on the common range. The left means with
complete common support agree within $7.5\,10^{-16}$.
The largest forbidden antiunitary entry is
$3.14\,10^{-11}$. [Recipe](four128s.job.json) ·
[Compact data](smooth/four_L128_P0_rand7000_smooth.npz) ·
[All rows](smooth128.txt)

### Transport

Use the stacked first-derivative fit, both filtered positions
at the same separation. Test the second moment on these same
positions without including it in the fit. The alternative
scalar is fitted directly to the second moment. The ranges
cover every separation tested at each width.

| Width | Separations | Smaller magnitude | Larger magnitude | Matrix relative error | Scalar relative error |
|---:|---:|---:|---:|---:|---:|
| 4 | 28–56 | nonreal at 32, 40, 48 | .290–.316 | .148–1.137 | .570–.920 |
| 5 | 32–56 | .0533–.0608 | .300–.313 | .031–.105 | .463–.679 |
| 7 | 44–56 | .0570–.0592 | .300–.305 | .033–.058 | .557–.644 |

At width 7 the individual left positions at $r=44$ give
$(.0571,.3051)$ and $(.0568,.3051)$. This reduces the
left-position dependence of the [one-sided test](PILOT.md).
However the independently inverted second-derivative
matrix $S$ still fails to have a real positive speed spectrum
on some of these same rows. Nor is the infinite-line
normalization reliable: the bulk $Q$ estimates do not give
a positive squared spectrum throughout. A small matrix error
can coexist with failure to resolve the smaller eigenvalue.

### Stress

Here are the unconstrained fits to the [folded forms](STRESS.md).
The two errors are relative residuals of the normalized
observations. The two last columns convert $A_2,A_4$ to
speeds **assuming** two unit-charge sectors, using the
formula in that note. A dash denotes a negative squared
speed.

| Width and subset | $A_2$ | $A_4$ | Error $ee$ | Error $jj$ | Slow | Fast |
|---|---:|---:|---:|---:|---:|---:|
| 4 all | .11918 | .013094 | .0891 | .0606 | .0697 | .338 |
| 4 far | .09875 | .011640 | .0780 | .0184 | — | .328 |
| 5 all | .11937 | .012837 | .0265 | .0492 | .0790 | .336 |
| 5 far | .10224 | .011704 | .0080 | .0112 | — | .329 |
| 7 all | .11396 | .012131 | .0057 | .0187 | .0624 | .332 |
| 7 far | .10774 | .011530 | .0003 | .0027 | .0189 | .328 |

The faster stress estimate differs by about ten percent from
the wider transport fits. The apparently close smaller estimates
at width 7 depend strongly on the chosen range. In particular
the far subset there has only two separations and two positions.
Small residuals cannot establish a microscopic central charge.
These are overlapping windows on one approximate state.

Reproduce with `python3 smoothfit.py smooth/four_L128_P0_rand7000_smooth.npz`
in this folder, NumPy, under a second. The analysis grid and
synthetic tests were committed before fetching the two-sided
measurements. Analysis by Codex (GPT-6), 2026-12-19.
No independent review.

## 256 sites, odd parity

**[Numerical.]** The [odd job](four256s.job.json)
`cd-current-four256s-20261219a` (18107327)
completed in 1h03m29s with exit 0:0. The entropy and
internal checks were below $2.69\,10^{-14}$. The state
and record hashes agree with the odd one-sided run.
The mean differences are zero on the right and below
$6.67\,10^{-16}$ on the left. The largest forbidden
block entry is $1.75\,10^{-11}$ to three significant figures.
[Complete output](smooth_odd.txt)

| Width | Separations | Smaller magnitude | Larger magnitude | Matrix error | Scalar error |
|---:|---:|---:|---:|---:|---:|
| 5 | 32–112 | .0371–.0723 | .2855–.3107 | .0259–.7742 | .469–.889 |
| 7 | 48–112 | .0582–.0590 | .2894–.2994 | .0101–.0987 | .504–.592 |
| 11 | 72–112 | .0587–.0589 | .2894–.2929 | .0153–.0590 | .519–.573 |

At width 11 the two separate left anchors differ by at
most .00020 in the smaller magnitude. The
[slow second-moment check](BRANCHES.md) still has a
strong dependence on distance. Here are the stress fits
using the 128-site convention including the assumption of
two unit-charge sectors for the final columns.

| Width and subset | $A_2$ | $A_4$ | Error $ee$ | Error $jj$ | Slow | Fast |
|---|---:|---:|---:|---:|---:|---:|
| 5 all | .11187 | .011305 | .0635 | .1144 | .0755 | .326 |
| 5 far | .10682 | .009004 | .0510 | .0121 | .1131 | .307 |
| 7 all | .10700 | .010221 | .0228 | .0609 | .0780 | .318 |
| 7 far | .10190 | .008928 | .0090 | .0063 | .0879 | .307 |
| 11 all | .10445 | .009454 | .0122 | .0225 | .0866 | .311 |
| 11 far | .10008 | .008961 | .0045 | .0064 | .0747 | .307 |

To reproduce, fetch the linked recipe as for the
[one-sided run](L256.md). Put both matching outputs side by
side in a local results directory DIR. Run
`python3 smoothfit.py DIR/*256_P1*smooth.npz` and
`python3 branches.py DIR/*256_P1*smooth.npz`
from here. The two-sided and energy-vertex analyses also
look beside the input for a one-sided comparison file
when absent in the repository. The hashes must still match.

## 256 sites, even parity

**[Numerical.]** The [even job](four256p0s.job.json)
`cd-current-four256p0s-20261219a` (18107326)
completed in 1h07m59s with exit 0:0. The entropy and internal
checks were below $2.63\,10^{-14}$. State and record hashes
match. Mean differences are zero on the right and at most
$2.36\,10^{-16}$ on the left. The largest forbidden entry
is about $1.88\,10^{-12}$. Use the commands above with P0
in place of P1. [Complete output](smooth_even.txt)

| Width | Separations | Smaller magnitude | Larger magnitude | Matrix error | Scalar error |
|---:|---:|---:|---:|---:|---:|
| 5 | 32–112 | .00585–.07814 | .28476–.31278 | .0560–1.021 | .466–.972 |
| 7 | 48–112 | .05693–.05775 | .29097–.30111 | .0109–.1211 | .502–.640 |
| 11 | 72–112 | .05743–.05762 | .29105–.29453 | .0158–.0581 | .522–.576 |

The wide-filter slow estimates sit about .0013 below
the odd estimates. The faster pair sits about .0016 above
them. The [projected test](BRANCHES.md) shows a similar
pattern of second errors across parities. At width five
a scalar can outperform the matrix even in aggregate.

| Width and subset | $A_2$ | $A_4$ | Error $ee$ | Error $jj$ | Slow | Fast |
|---|---:|---:|---:|---:|---:|---:|
| 5 all | .11137 | .011506 | .0657 | .1143 | .0647 | .327 |
| 5 far | .10451 | .009171 | .0540 | .0141 | .0958 | .309 |
| 7 all | .10655 | .010394 | .0228 | .0601 | .0686 | .319 |
| 7 far | .10159 | .009090 | .0092 | .0083 | .0804 | .308 |
| 11 all | .10390 | .009619 | .0112 | .0217 | .0775 | .313 |
| 11 far | .09973 | .009084 | .0032 | .0054 | .0673 | .309 |

At width 11 the far subsets now return two positive squares
in both sectors, with a larger speed between .307 and .309
under the unit-charge assumption. The corresponding slow
estimates .067 and .075 differ by much more than the transport
estimates across the two parities. These are finite-size
diagnostics with unknown systematic error.
