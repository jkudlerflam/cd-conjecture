# How stable is the stress lower bound on central charge?

**[Proved, conditional error test.]** Assume precisely the
[folded stress identification](STRESS.md), with positive
Virasoro charges, nonnegative highest weights and speeds
shared across the observed states. Highest weights may
depend on the state. At finite length impose a quantitative
error hypothesis, stated below. It is **not established** for
the qubit chain. The question is how small this error would
have to be to distinguish a charge above one.

## Normalization and interval elimination

For either $j=2,4$ divide the measured $4\pi^2 C_{ee},4\pi^2 C_{jj}$
by the corresponding filtered $K_4^+,K_4^-$, calling the result
$y$. Write $r=4k^2 K_2^\pm/K_4^\pm$ with both kernels filtered
before division. Each grid value has $r>0$. Require row by row
$$
              |y-A_j+rB_j|\le\epsilon A_j,\qquad A_j>0,\ B_j\ge0.
$$
This uses the leading stress term as reference, even near a
zero of the full signal. It permits independent errors in
overlapping rows. With $x_j=1/A_j$ and $q_j=B_j/A_j$ the
allowed interval for each state is
$$
 \max\left(0,\max_i\frac{1-\epsilon-x_j y_i}{r_i}\right)
       \le q_j \le
 \min_i\frac{1+\epsilon-x_j y_i}{r_i}.
$$
Comparing each lower line to each upper line and intersecting
across states gives the exact interval for $x_j>0$.
Relax the connection between the two $q_j$ and take the worst
case of Cauchy–Schwarz over these two intervals. Every admissible
strip theory then satisfies
$$
       c_{\rm total}\ge\frac{A_2^2}{A_4}
       \ge\frac{\inf x_4}{(\sup x_2)^2}.
$$
An empty interval indicates failure of the error hypothesis.
A small lower bound in this relaxation need not be attainable
by a physical theory.

A more specific test fixes a common speed and a total charge
$C>0$. Now $x_4=C x_2^2$ and $q_2=q_4=\sum_a h_a/C$ within
each state. Compare the lower and upper lines **across both
observables** using this substitution. Each comparison is a
quadratic inequality on the positive half-line. Intersect
the linear and upward-opening constraints and remove the
open intervals excluded by downward-opening ones. This
exactly tests compatibility in the common-speed moment
model. The witness speed is $1/\sqrt{C x_2}$. In both
tests feasibility is monotone in $\epsilon$.

## Observed thresholds

**[Numerical, exploratory.]** Use the [two-sided measurements](SMOOTH.md)
and the original windows. Each 256-site row combines both
parities. The 128-site rows use even parity alone. All
thresholds are percentages of the leading term. The first
column of errors is the minimum to fit the relaxed equations.
The second is the minimum for the relaxed bound to allow
$c_{\rm total}\le1$. The third is the minimum to fit $C=1$
with one speed, shown in the last column.

| Sites | Width | Subset | Fit | Allow at most one | Common speed at one | Speed |
|---:|---:|---|---:|---:|---:|---:|
| 128 | 7 | all | .750% | .922% | 8.81% | .384 |
| 128 | 7 | far | .070% | .070% | 3.87% | .415 |
| 256 | 5 | all | 9.01% | 9.29% | 9.66% | .332 |
| 256 | 5 | far | 4.45% | 4.67% | 6.68% | .328 |
| 256 | 7 | all | 4.12% | 4.30% | 5.34% | .324 |
| 256 | 7 | far | .758% | 1.49% | 5.08% | .327 |
| 256 | 11 | all | 1.16% | 2.24% | 4.59% | .324 |
| 256 | 11 | far | .367% | .649% | 3.38% | .335 |

For instance with 2% error at width 11, using every tested
distance gives a conditional lower bound 1.0204, but using
the far half alone gives .7408. The latter needs a tolerance
below .649% for this test to give a bound above one. Even
fitted leading coefficients drifting by a few percent
between windows matter here. The stronger single-speed test
is more stable across distances, **but it adds a hypothesis**.
No microscopic lower bound follows at this stage.

## Reproduction

From this directory with NumPy, put the two matched pairs of
256-site files into DIR following [the instructions](SMOOTH.md).
Run the following, taking a few seconds. Inputs are ordered by
parity. Missing entries marked nan denote infeasibility.

```sh
python3 stress_region.py smooth/*128*.npz
python3 stress_region.py DIR/*256*smooth.npz
python3 unit_stress.py smooth/*128*.npz
python3 unit_stress.py DIR/*256*smooth.npz
```

[Interval implementation](stress_region.py) ·
[128](region128.txt) · [256](region256.txt) ·
[Common-speed implementation](unit_stress.py) ·
[128](unit128.txt) · [256](unit256.txt)

Synthetic tests include varying weights and 30 common-speed
examples at three charges. Both solvers check witnesses.
As a separate numerical check, uneliminated SciPy linear
programs agreed on 120 endpoint tests for the joint 256-site
data. Direct differential evolution over speed and the two
weights reproduced all six joint common-speed minima to
within $10^{-7}$. The computations use floating point.
Codex (GPT-6), 2026-12-19. No independent review.
