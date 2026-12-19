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
