# The entire folded inverse problem with unrestricted speeds

**[Proved infimum brackets on finite measured arrays.]**
Take all [folded kernel hypotheses](FOLDED.md), permitting
an arbitrary finite number of pairs with independent
positive right and left speeds, real overlaps on all
four probes, and no uniform speed cap. Minimize over
the full continuum of speeds, including limits with
unbounded ratios. The table gives **raw** relative
errors. The two-channel column omits flux and uses the
RMS of covariance and energy errors. The last column
uses all three.

| State | Two channels | Three channels |
|---|---|---|
| Four-term 128 even | .0165094–.0165100 | .0141009–.0141014 |
| Four-term 256 even | .0101570–.0101576 | .0116340–.0116345 |
| Four-term 256 odd | .0102812–.0102818 | .0110024–.0110029 |
| Phase 1.53 at 128 even | .0169806–.0169831 | .2196536–.2196539 |

For the [phase-1.53 data](PHASE128.md) the reflection
floor .219216 already explains most of the remaining
three-channel error. On the four-term 256-site states
the unrestricted infima are within about one percentage
point of the [explicit two-pair fits](FOUR.md).
The infima do **not** provide finite velocity estimates
or evidence for many modes. The freedom to send a
speed to infinity explains why small corrections can
be attained in this enlarged model.

## Compactifying both positive cones

By [separating the speed degrees](ESCAPE.md), it
suffices to compute covariance and energy distances
to two independent cones and take the known flux
distance. For the first two an exchange of the two
branches with their overlaps changes nothing. Use
speed magnitudes $(1+t,1-t)$ with $0\le t<1$ and
absorb the overall scale into the free overlaps.
In each separate cone the channel scale and probe
congruence may likewise be absorbed.

Write $z=\sqrt{1-t}$, so the fractions are
$\alpha=z^2/2,\ \beta=1-\alpha$ respectively.
Use the covariance pencil as it stands. In energy,
multiply the left-moving row and column of each
two-by-two kernel by $1/z$. This is an invertible
change of overlaps for $z>0$. It gives a regular
limit at zero. Indeed, in the Wick factorization the
two middle velocities are $2-z^2,z^2$. For the
first middle branch the two elementary links on
each side are a direct kernel and an image divided
by $z$. For the second they are $z$ times an image
and a direct kernel after moving one $z$ from the
velocity to each side. The image numerator contains
$\alpha\beta$, so every apparent pole at zero is
removable, also for the direct functions by the sine
limit. Include zero by continuity when computing
infima.

At each $z$, arbitrary multiplicity is represented
by an eight-by-eight positive matrix of stacked
overlaps. The image of its four blocks has coefficients
$K_{RR},K_{LL},K_{RL},K_{LR}$ in the corresponding
order. A finite list of such matrices gives an upper
bound. To prove a lower bound it suffices for a
separator to have a negative semidefinite adjoint
at **every** $z$ on the compact interval.
## Rigorous shape coverage

Divide $[0,1]$ into three equal parts. Use 64 Chebyshev
nodes and the [ellipse and Bernstein argument](TILT.md#a-uniform-analytic-remainder)
on each. For clarity, the following bounds include the
endpoint where the speed ratio diverges. On the ellipse
of parameter three for any part,
$$
 -1/9\le \Re z\le10/9,\qquad |\Im z|\le 2/9.
$$
The real parts of the fractions lie in
$[-2/81,83/81]$ and their moduli are below two.
Thus an image argument in units of $\pi$ stays at
real distance at least $1/32-2/81>1/160$ from the
integers. Its numerator after either of the above
rescalings is bounded by $8\pi^2$.
For a direct argument $u$, $|\Re u|\le
(83/81)(15/16)<32/33$. Hence
$|\sin(\pi u)|\ge 2|u|/32$ by the elementary real
sine bound and $|\sinh x|\ge |x|$.
Cancelling the fraction and using link separation
at least $1/64$ bounds the direct kernel by
$\pi^2\,32^2\,64^2/4<1.1\cdot10^7$.
In particular each scaled energy kernel is analytic
and bounded by $10^{15}$ on all three ellipses,
using $|2-z^2|<4$ for the remaining middle weight.
The aliasing bound $6\cdot10^{15}3^{-64}$ is below
the $10^{-13}$ ball inflation on every Bernstein
coefficient.

The [checker](all_speeds.py) proposes positive factors
on a rational grid, refining at large violations of
the adjoint sign. It evaluates the final factors on
the interval-enclosed kernels for a primal bound.
For the dual, subtract a small multiple of the list
of identities from a trial separator. After restriction
to smaller Bernstein intervals certify negativity
of every coefficient by leading minors in 192-bit
balls. The observed pairing divided by the separator
norm bounds the individual error from below. As in
the [finite-band check](THRESHOLD.md#certificate),
neither a sampling assumption nor a solver tolerance
is used to justify a bound.

## Reproduction

Run here with the [dependencies](requirements.txt)
in about a minute on one CPU. See the
[full enclosures](all_speeds.txt) including the unit
metric and separate channel infima. Normalizations
are taken on the [prepared arrays](COMMON.md#audit).

    OPENBLAS_NUM_THREADS=1 python3 all_speeds.py even128 even256 odd256 128 --parts 16

Codex GPT-6, 2026-12-19. No independent review.
