# A speed spread without reciprocity or a pair count

**[Proved bounds on the arrays, conditional physics.]**
In the [four-term qubit data](FOUR.md), all three states
(128 even, 256 even, 256 odd) require the following
speed ratios under the [folded current model](FOLDED.md)
with **arbitrary** positive right and left speed magnitudes
and any finite number of independently reflected pairs.
Use the raw metric on all placements and include both
speeds of each pair contributing to the probes.

| Relative raw correction allowed | Required largest / smallest speed |
|---|---:|
| 5% | greater than 3 |
| 10% | greater than 2 |

In fact the certificate only uses covariance and energy.
If their relative channel errors are $e_C,e_H$, the same
conclusion holds whenever $e_C^2+e_H^2\le3\epsilon^2$
at the listed $\epsilon$, with **no** condition on flux.
At 5% this covers an RMS error of 6.12% on the two
channels. Feasibility within budget follows separately
from the [explicit reciprocal fits](FOUR.md).

Unlike the [reciprocal calculation](SPREAD.md), this
allows the extremes to lie on opposite branches of
the same pair. It does not alone force multiple pairs.
The [one-pair support bound](SUPPORT.md) provides a
separate obstruction on the three-channel data. Both
tests are conditional on the probe model and on small
enough errors on the finite strips. No central charge
or thermodynamic error estimate follows.

## From a continuum of speeds to positive matrix tests

Write the branch speeds as $s(1+t),s(1-t)$. Set
$T=(r-1)/(r+1)$ for a proposed overall ratio ceiling
$r\in\{2,3\}$. Necessarily $|t|\le T$. On a candidate
interval $[a,b]$ for the smallest speed each pair obeys
$$
       a/(1-|t|)\le s\le rb/(1+|t|).
$$
Let $C(t),H(t)$ be the lists of two-by-two kernels
at $s=1$ with the [specified filters and scales](COMMON.md#audit).
Each pair contributes the congruences of $C(t),sH(t)$
by the same four-by-two probe matrix. For a test list
$R=(R_C,R_H)$ the pairing with this prediction is
a quadratic form on the eight stacked overlap entries.
Denote the corresponding symmetric matrices by
$P(t),Q(t)$, respectively, before the factor $s$.
In indices the block $i,j$ is the sum of the kernel
entries $K_{g,ij}$ times $R_g$, followed by overall
symmetrization.

To make the pairing nonpositive on the entire band
it suffices by linearity in $s$ to verify
$$
 (1-|t|)P(t)+aQ(t)\preceq0,\qquad
 (1+|t|)P(t)+rbQ(t)\preceq0
$$
on both signs of $t$. For the final half-line
$a=1/4,\ b=\infty$ replace the second test by
$Q(t)\preceq0$. A separator with
$\langle R,Y\rangle>\sqrt3\epsilon\|R\|$ then
excludes every allowed sum on that interval by
Cauchy–Schwarz. Here $Y$ contains the two observed
unit-norm channels. Bisect $[0,1/4]$ as necessary.
The solver only proposes separators. The [checker](tilt_bound.py)
proves both the pairing margin and all matrix inequalities
on every piece of this exhaustive cover.
## A uniform analytic remainder

Use the 64 Chebyshev roots on $[-1/2,1/2]$ and
interpolate the unscaled covariance and energy kernels.
The ellipse given by $t=(z+z^{-1})/4$ for $|z|=3$
has $|t|\le5/6$. Hence the two branch fractions
$(1\mp t)/2$ have real parts in $[1/12,11/12]$
and modulus at most $11/12$. Every coordinate is
between $1/32$ and $31/32$, and sites on each kernel
link are separated by at least $1/64$ in strip units.
For a direct link the real part of the sine argument
in units of $\pi$ therefore stays at distance at
least $1/768$ from the integers. For an image link
use the convex combination of the coordinates with
the real parts of the fractions. As
$|\sin(\pi(x+iy))|\ge|\sin(\pi x)|\ge2\,\mathrm{dist}(x,\mathbb Z)$,
the kernels are analytic throughout the closed ellipse.
Every elementary covariance is bounded in modulus
by $\pi^2\,384^2$. Each unscaled energy entry is
bounded by $(11/3)(\pi^2\,384^2)^2<10^{13}$, also
after nonnegative normalized filtering.

By Laurent coefficient integration on $|z|=3$ the
Chebyshev coefficients of either kernel have modulus
at most $2\cdot10^{13}3^{-k}$. At the 64 roots,
each higher Chebyshev polynomial aliases to zero or
a signed polynomial of degree below 64, by the cosine
formula. Thus summing twice the coefficient tail
bounds the interpolation error by
$4\cdot10^{13}3^{-64}/(1-1/3)<10^{-15}$.

The [kernel checker](cheb.py) converts the interpolant
to Bernstein coefficients by the cosine transform and
degree elevation. In degree $k$ the coefficients of
$T_k(2x-1)$ are
$(-1)^{k-i}\binom{2k}{2i}/\binom{k}{i}$ by taking
the real part of $(\sqrt{x}+i\sqrt{1-x})^{2k}$.
Restrict to $[0,T]$ and obtain the other sign by
interchanging the two branches. Inflate every coefficient
by $10^{-15}$ before applying the channel scales.
This encloses the pointwise remainder because the
Bernstein weights are nonnegative and sum to one.
At each point one may add the same actual remainder
to every coefficient for that entry. Multiply by
$1\pm|t|$ or elevate unchanged terms to degree 64,
then verify strict negative definiteness of every
matrix coefficient by leading minors in 192-bit
balls. Convexity proves the desired inequalities
throughout the interval.

## Reproduction

Run here with the [dependencies](requirements.txt) on
one CPU in under a minute.

    OPENBLAS_NUM_THREADS=1 python3 cheb.py
    OPENBLAS_NUM_THREADS=1 python3 tilt_test.py
    OPENBLAS_NUM_THREADS=1 python3 tilt_bound.py

The [direct comparisons](tilt_test.py) test the scaled
quadratic forms on random probe vectors and both signs
of speed asymmetry against the original strip model.
See the [errors](tilt_test.txt), [proposal code](tilt.py)
and [verified covers](tilt_bound.txt).

Codex GPT-6, 2026-12-19. No independent review.
