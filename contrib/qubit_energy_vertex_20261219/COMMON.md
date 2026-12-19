# How far must the dimensions move to fit one speed?

**[Proved, conditional test.]** Use the [strip hypotheses](WARD.md)
with one primary dimension $\delta_i$ per diagonal probe.
It may differ between probes. Require a single positive speed
$v$ for all probes and geometries. Write $G,D,B$ for each
measured energy vertex, derivative and weight combination in
that note. The ideal signals would satisfy
$G=vD+w_i B$, $w_i=v\delta_i$.

Allow each of $G,D,B$ in **every row** its own change by
at most $\epsilon$ times its observed magnitude, $0\le
\epsilon<1$. A zero must stay zero. This even allows mutually
inconsistent corrections to rows with overlapping supports,
so impossibility in this model is a necessary discrepancy
for a physically consistent fit. A successful fit need not
correspond to an actual state. The bounds refer to these
combined signals, with no probability model.

For $G\ne0$, $d=D/G$ and $b=B/G>0$, the exact feasibility
condition at nonnegative dimensions is
$$
          |1-vd-w_i b|\le\epsilon(1+v|d|+w_i b).
$$
Indeed each change contributes an independent symmetric
interval to the mismatch, and their sum fills the indicated
interval. This is equivalent to
$$
 \frac{1-\epsilon-(d+\epsilon|d|)v}{(1+\epsilon)b}
 \ \le w_i\le\
 \frac{1+\epsilon-(d-\epsilon|d|)v}{(1-\epsilon)b}.
$$
Include the extra lines $a v\le w_i\le z v$ for a hypothesized
dimension interval $[a,z]$, omitting the upper line for
infinite $z$. For each probe require every lower line to lie
below every upper line. These are scalar linear constraints
on $v$. Intersect their intervals across all probes with
$v>0$. Bisection in either $\epsilon$ or $z$ is monotone.
The [implementation](common.py) checks the sign requirement,
verifies witness errors, and tests a synthetic set with free
dimensions and 20 with prescribed unit dimensions.

## 128 sites, even parity

**[Numerical, exploratory.]** Use all 27 geometries at radius
three, the original pair $n,K_1$ and then all four probes.
The last two columns give one pair-only witness.
[All stencils and witnesses](common128.txt)

| Dimensions allowed | Minimum error, pair | Minimum error, all | $v$ at pair fit | $\delta_n,\delta_{K_1}$ |
|---|---:|---:|---:|---:|
| 1 | .3626 | .3626 | .1517 | 1, 1 |
| .8–1.2 | .3003 | .3003 | .1587 | .8, 1.2 |
| .5–1.5 | .1895 | .1895 | .1770 | .5, 1.5 |
| 0–2 | .1123 | .1123 | .1729 | .399, 2 |
| Nonnegative | .0297 | .0388 | .0653 | 1.177, 8.761 |

Even allowing independent 5% corrections and arbitrary
nonnegative dimensions, the larger of the pair's dimensions
must reach about **5.08**. At 10% the required cap is about
**2.35**. These values quantify the tradeoff in a common-speed
explanation. They are neither measured dimensions nor a
general exclusion of conformal scaling. Mixing several
dimensions inside a probe, boundary corrections, state
errors and energy improvements can change the premise.

Run `python3 common.py DIR/*128*vertex.npz` with the
[matched inputs](WARD.md), NumPy, about one second. As a
separate implementation check, SciPy linear programming on
the uneliminated inequalities at the tabulated optima before
rounding, offset by $\pm10^{-6}$, agreed on all 20 feasibility
decisions. These minima use floating point. Keep these error
levels and intervals for both 256-site runs.
Codex (GPT-6), 2026-12-19. No independent review.

## 256 sites, even parity

The [same grid](common_even.txt) on the [36 GB measurement](WARD.md)
at radius three gives the following minima.

| Dimensions allowed | Pair | All four |
|---|---:|---:|
| 1 | .40342 | .40342 |
| .8–1.2 | .34502 | .34502 |
| .5–1.5 | .24080 | .24080 |
| 0–2 | .09456 | .09456 |
| Nonnegative | .03119 | .03820 |

The minimum dimension cap at 5% falls from 5.08 to 3.875
and at 10% from 2.35 to 1.849. Thus the unit-dimension
obstruction grows on this grid while a fit with freely
chosen dimensions below two now works at 10% on the even
state. Neither comparison extrapolates to infinite length.

## 256 sites, odd parity

At radius three the [odd-parity run](common_odd.txt)
gives the same ordering as the even state.

| Dimensions allowed | Pair | All four |
|---|---:|---:|
| 1 | .39501 | .39501 |
| .8–1.2 | .33609 | .33609 |
| .5–1.5 | .23055 | .23055 |
| 0–2 | .08801 | .08801 |
| Nonnegative | .03157 | .04042 |

At 5% the minimum cap is 3.586, at 10% it is 1.670.
Both 256-site parities thus require more than 39% under
unit dimensions and less than 10% if allowed to choose
dimensions independently within $[0,2]$. This compares
two states at one size, with separate fits. It does not
bound the effect of operator mixtures or confine infrared
dimensions.

The [mixed-pair test](CROSS.md) tightens these bounds
using both orientations of the measured off-diagonal
vertices and the same per-probe dimensions.
