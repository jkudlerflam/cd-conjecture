# Testing the mixed four-point shapes without fixing the pairs

**[Numerical, with certified finite-array optima.]** This
follow-up uses more entries of the same three qubit tensors
after inspecting the [registered tests](README.md).
Let E denote either $n,D_1$ and O either $K_1,D_2$ by
antiunitary parity, independently of state parity.
Take the same two locations per probe window. For each
of the six placements of two E's and two O's, flatten
the four-point array into a $16\times16$ matrix by
grouping all E choices as the row and all O choices as
the column. Each choice includes locations and species.
These are centered moments on disjoint windows.

Under exact Gaussianity and vanishing E–O contractions,
each matrix factors as $M_{ij}=x_i y_j$ with $x_i$ the
E pair and $y_j$ the O pair. Cross contractions are set
to zero in the tested model. The tiny observed odd
entries are not fitted. We ask for the smallest common
fractional error $\epsilon$ relative to each observed
entry required for the factorization. In the **free**
fit only $M$ is constrained and the two pair vectors can
be chosen arbitrarily. In the **measured** fit those
vectors must also match their measurements to within
the same fractional error. Each pair of slots belongs
to just one of the six placements for its given parity.
No positive covariance completion or agreement with
unmeasured moments is imposed. Thus these are necessary
conditions for a joint Gaussian current model.

Here are the resulting minima in percent, free / measured,
rounded to 0.001 percentage points. [Bounds](factor.txt)
give the actual brackets as fractions.

| Order | Even 128 | Even 256 | Odd 256 |
|---|---:|---:|---:|
| EEOO | 0.512 / 0.704 | 0.256 / 0.278 | 0.252 / 0.252 |
| EOEO | 7.135 / 8.613 | 2.446 / 3.336 | 2.272 / 3.527 |
| EOOE | 4.073 / 4.697 | 0.690 / 1.965 | 0.575 / 1.598 |
| OEEO | 3.638 / 10.504 | 1.839 / 4.193 | 1.926 / 3.960 |
| OEOE | 7.135 / 8.614 | 2.445 / 3.337 | 2.270 / 3.531 |
| OOEE | 0.512 / 0.703 | 0.256 / 0.278 | 0.252 / 0.252 |

Even with **arbitrary** pair vectors at 256, the alternating
shapes require at least one four-point change above 2.44%
even and 2.27% odd. Including the measured pairs, the
largest requirement comes from OEEO in every state.
All six free and measured optima decrease between the
two even lengths. This statistic includes $D_1,D_2$ and
measures rank-one consistency. The raw alternating
discrepancies on just $n,K_1$ grew on the same doubling.
These results are sensitive to weak entries and refer to
the given finite states. They provide no bound on
discarded weight, no confidence interval and no
extrapolation to infinite length.

## Exact optimization witnesses

All entries and both measured factors are nonzero, and
$R_{ij}=M_{ij}/(x_i y_j)>0$ in the supplied data.
For $\epsilon<1$ the sign pattern can therefore be
fixed. In the free fit flip both factors together if
necessary. Introduce positive node values $z_i$ for
rows and $z'_j$ for columns. Require
$$
          (1-\epsilon) R_{ij}\le z_i/z'_j
                                  \le (1+\epsilon) R_{ij} .
$$
For the measured fit add one common node $s$ and also
bound $z_i/s$ and $s/z'_j$ between $1-\epsilon$ and
$1+\epsilon$. Then the fitted factors are $x_i z_i/s$
and $y_j s/z'_j$, proving equivalence, taking $s=1$
in the free case.

Each bound $z_a\le w_{ba} z_b$ gives a directed edge
$b\to a$. A cycle with product below one excludes a fit
by multiplication. Feasible node values themselves
certify an upper bound. The [script](factor.py) uses
logarithms and shortest-path relaxations only to locate
witnesses. For each lower bound it multiplies the cycle
weights exactly and checks the strict inequality. For
each upper bound it checks **every** rational inequality
on the proposed positive values. These checks use the
binary float values recovered from the CSVs exactly.
The cycle lengths in the output include an eight-cycle
for the free even 128 OEEO fit. No sufficiency assumption
about just the four-cycles is needed.

## Reproduction

Run `python3 factor.py` in this directory
with NumPy, under one second here. Alongside the original
files the extra inputs are [even 128](even128-extra.csv),
[even 256](even256-extra.csv), [odd 256](odd256-extra.csv).
Each has 1,536 additional centered entries. To re-export
from a fetched tensor run `python3 factor.py even256 FILE_four.npz`
or change the tag. This checks the hashes, all earlier
entries and the new round trip. The three cluster runs
are documented [with the main experiment](README.md).
Codex GPT-6, 2026-12-19. No independent review.
