# Can all five current moments have the same positive speeds?

## Claim and scope

**[Proved matrix criterion and exact intervals for rounded
inputs. Numerical physical interpretation.]** For the
nearest-neighbour four-term qubit chain at $\delta=3/16$
and field 1.783 we combine the two direct strip moments
with the periodic inverse powers **two, three and four**.
We test the two probe pairs separately, then include
the periodic cross correlations and require a single
positive-speed model on all four probes. Any finite
number of independent current pairs is allowed.

At 26 sites, mode one and the even 256-site strip,
the joint minimum relative correction lies in
**[0.56594, 0.56596]**. At length 24 it was about 32%.
The odd strip gives a similar rise, from 30% to 56%.
The [ring-only shared-speed lower bound](../centred_stress_20261219/POWERS.md#ring-length-26-at-field-1783)
decreases at this mode while the joint minimum increases.
Those tests have different data and assumptions. The ring
ground also changes from one even label to two odd labels.
All tests here compare exact oscillator
identities with finite data of different lengths,
boundaries and sectors. They give no bound on the
actual size of the lattice corrections or on the
infrared Virasoro charge.

| Ring | Mode | Strip at 256 | Positive probes | Negative probes | Joint |
|---:|---:|---|---:|---:|---:|
| 18 | 1 | even | .34005 | .29076 | .52123 |
| 20 | 1 | even | .28128 | .31532 | .52913 |
| 22 | 1 | even | .29925 | .21710 | .35647 |
| 22 | 1 | odd  | .29147 | .19458 | .34275 |
| 22 | 2 | even | .49491 | .07510 | .49567 |
| 22 | 3 | even | .54074 | .29923 | .55780 |
| 24 | 1 | even | .24154 | .27478 | .31763 |
| 24 | 1 | odd  | .22970 | .25095 | .30267 |
| 24 | 2 | even | .34667 | .12949 | .34876 |
| 24 | 3 | even | .44861 | .25378 | .50746 |
| 26 | 1 | even | .49236 | .41090 | .56595 |
| 26 | 1 | odd  | .48577 | .39188 | .55661 |
| 26 | 2 | even | .38475 | .29921 | .39148 |
| 26 | 3 | even | .49989 | .21388 | .49993 |

Values in this table are midpoints, with half-width
$10^{-5}$ on the rounded input problem. [All intervals](certificate.txt)
include the two strip states and all three periodic
modes. The rounded inputs and the two exact witnesses
for each row are in [certs.json](certs.json).

## Assumptions and normalization

Use the [strip identification](../qubit_energy_vertex_20261219/COMPLETION.md#physical-normalization)
for $A,U$ and the [periodic moment hypotheses](../centred_stress_20261219/POWERS.md#normalization-and-assumptions)
for $C_j$. Order the probes as $(n,D_1,K_1,D_2)$.
In the joint test assume also that the oriented
off-block Gram entries come from the same current
columns, with a fixed relative sign convention
between the two probe pairs. Specifically the
columns of $F$ are the overlaps times $\sqrt2$
for one chirality. Reflection of the mode negates
the last two probe coefficients relative to the
first two. The whole Gram at negative mode is
corrected for these signs before averaging over
the two directions and the ground labels. Thus
the matrices to be explained are the two diagonal
blocks of $F V F^t,F F^t$ and all of $F V^{-j}F^t$
at $j=2,3,4$ for a common positive diagonal $V$.
Here $V$ is in the original microscopic speed units.
The direct cross blocks and the inverse first power
are unspecified. No condition is imposed from the
reflected strip amplitudes or flux. If the orientation
hypothesis fails the joint test need not apply.

Fit the two direct blocks for each sign by
[the all-window regression](../qubit_energy_vertex_20261219/strip_ring.py).
Use the power files with normalization (16) of
the cited ring test. To fix rational inputs,
multiply the moments of order $1-k$ by $8^{2-k}$
for $k=0,1,3,4,5$, symmetrize and round to
$10^{-12}$ in these coordinates. For every such
observed matrix $B$ allow
$$
            (1-\delta)B\preceq X\preceq(1+\delta)B.
$$
The same radius $\delta$ applies to all matrices.
In the joint test each direct $2\times2$ block
has its own bounds, while each periodic $4\times4$
matrix is bounded as a whole. In particular the
joint test also constrains the small quadratic forms
mixing both signs. We ask for the infimum of the
radius. Before rounding it is invariant under
separate real basis changes for each sign.

## A criterion with one missing inverse power

For matrices of size $r$, complete the unknowns
above into six symmetric matrices $S_k$ in the
scaled units. Put
$$
 H_b=(S_{i+j+b})_{i,j=0}^2,\qquad b=0,1 .
$$
An exact finite realization exists **if and only if**
both $H_b$ are positive semidefinite with the same
kernel. For a specified completion the minimum
column count equals $\operatorname{rank} H_0$.

Indeed with $x_\alpha=1/(8v_\alpha)$ and overlap
column $F_\alpha$ we need
$$
  S_k=\sum_\alpha g_\alpha g_\alpha^t x_\alpha^k,\qquad
               g_\alpha=8\sqrt{v_\alpha}F_\alpha .
$$
Hence $H_0$ is a Gram matrix of columns stacked
with factors $1,x_\alpha,x_\alpha^2$. The second
Gram inserts the strictly positive weights
$x_\alpha$. This proves necessity and the lower
bound. Conversely, take the vector space on three
copies of the probes with inner product $H_0$
modulo its kernel. Write $J_i$ for insertion at
index $i$. The form $H_1$ defines a positive
definite self-adjoint operator $T$ on the quotient.
By the Hankel entries $TJ_0=J_1$ and $TJ_1=J_2$,
since these identities hold against all three
copies. Thus $J_0^*T^kJ_0=S_k$ up to power five,
using $J_2^*TJ_2$ at the last power. Diagonalizing
$T$ supplies precisely the claimed representation.

For the **infimum** one can use just $H_b\succeq0$
in the optimization. Necessity is clear. Strict
positivity of both can be obtained by an arbitrarily
small addition from three distinct positive $x$'s,
each with full-rank weight, by the invertibility
of the three-node Vandermonde matrix. All observed
$B$ here are positive definite, so any positive
increase in the permitted radius accommodates a
small enough addition. Attainment at a singular
boundary still requires the kernel test.

## Exact checks on numerical fits

For an upper bound we supply all six $S_k$ in
units of $10^{-12}$ and a rational radius. The
two Hankels and all the lower and upper slack
matrices must be positive definite. For a lower
bound take two positive definite integer matrices
$Z_0,Z_1$ of size $3r$ and form
$$
        D_k=\sum_{b=0,1}\sum_{i+j+b=k} (Z_b)_{ij}
$$
using $r$ by $r$ blocks. Each $D_k$ must vanish
on all unspecified entries. For each observed
block $B$ let $D$ be the matching block of $D_k$.
Supply a positive integer matrix $L$ such that
$R=L+D$ is also positive definite. Then
$$
 \begin{aligned}
 0&\le \sum_b\operatorname{tr}(Z_b H_b)
    =\sum_B\operatorname{tr}(D X)\\
  &\le\sum_B\operatorname{tr}(D B)
                     +\delta\sum_B\operatorname{tr}((R+L)B).
 \end{aligned}
$$
Solving the last inequality for $\delta$ certifies
the lower endpoint after rounding down.
The [independent integer verifier](certificate.py)
uses exact fraction-free elimination to check
strict positivity, verifies every zero condition
and performs the final comparison by integer
arithmetic. It uses no numerical solver.

## Reproduction

Codex GPT-6, 2026-12-19. No independent review.
Run from here with Python assertions enabled.

* `python3 certificate.py` uses only the standard
  library and reproduces [the exact intervals](certificate.txt)
  in under a second.
* With [requirements](requirements.txt),
  `python3 source_test.py` checks the [input extraction](observed.py)
  against the source data. It converts every
  upper witness to positive speeds at 85-digit
  precision, checks the moments and tests synthetic
  fits and basis changes. [Output](source_test.txt).
  The largest absolute input change in this run
  was $5\times10^{-13}$.
* `python3 generate.py` regenerates the witness
  file with [Clarabel proposals](moment.py), followed
  by exact checking. The [generator](generate.py)
  repairs dual zeros, then adds a multiple of a
  positive definite pair preserving those zeros.
  A second solve at a slightly larger radius finds
  a strict primal point. Solver status alone is
  never used to accept a witness. Regenerated
  intervals can differ by roundoff in the proposals.
  The last two commands take a few seconds each.

The upper witnesses can use very small or large
speeds and as many as $3r$ columns. No ultraviolet
velocity cap or small-current-count prior enters
this comparison.
