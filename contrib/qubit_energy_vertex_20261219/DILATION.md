# A joint certificate for the two even qubit states

**[Proved for the printed finite inputs, conditional on the
model.]** Use the [mixed-basis strip test](MIX.md) for
$n,D_1$ at 128 and 256 sites. Require a single positive speed,
a common real dimension matrix $\mathcal D$ with nonnegative
real eigenvalues, the same strip state for these two even
parities and a closed two-dimensional primary space. Allow
independent 5% changes in the matched two-point entries and
independent **20%** changes in the Ward signals as defined
there. The two tests cannot both hold for [the supplied
radius-three numbers](witness.json). The certificate uses
neither a prior dimension cap nor orthogonality of the basis.

The key extra condition compared with the trace-only test
is that the matrix governing the Ward weights must generate
the observed **change of the two-point matrix**, in both
directions. The result concerns the specified finite states,
geometry matching and error budgets. It does not measure
their true errors, prove multiple velocities, or determine
the infrared field content.

## Linear restrictions from the exponential

Write $T=\operatorname{tr}\mathcal D$, $k=\log 2$,
$h$ for half the absolute eigenvalue difference. Thus
$0\le h\le T/2$. With continuous values at zero put
$$
 s=T/2+h\coth(kh),\qquad \Gamma=\sinh(kh)/h .
$$
Cayley–Hamilton gives $(\mathcal D-TI/2)^2=h^2 I$.
Separating even and odd powers gives the two scale changes
$$
 F=2^{-\mathcal D}=2^{-T/2}\Gamma(sI-\mathcal D),\qquad
 F^{-1}=2^{T/2}\Gamma((s-T)I+\mathcal D).
$$
By [the determinant argument](MIX.md#cross-the-two-grids),
$.94\le T\le2.57$. For these endpoints use
$$
\begin{aligned}
  1.442&\le s-T/2\le1.316+.1915T,\\
  2^{T/2}/\Gamma&\le 1.125+.931T,\\
  2^{-T/2}/\Gamma&\le1.303-.276T.
\end{aligned}                                                    \tag{1}
$$
Indeed $\Gamma\ge k$. The function $y\coth y$ increases
and is convex on $y\ge0$, by $\sinh(2y)\ge 2y$ and second
derivative $2(y\coth y-1)/\sinh^2 y$. Use the endpoint
chords for $(T/2)\coth(kT/2)$ and $2^{\pm T/2}/k$.
The verifier checks the outward rounding at both endpoints.

## Bounds on every directional matrix entry

For either direction write $A,B$ for minus the symmetrized
measured two-point matrices in the input and output lengths.
Use each crossed geometry separately. Write $F_*$ for $F$
or $F^{-1}$ as appropriate. The true matrices would satisfy
$B'=F_*A'F_*^t$. The two measured off-diagonal entries have
the same sign before symmetrization, so entrywise
$|A'-A|\le\eta|A|$, $|B'-B|\le\eta|B|$, $\eta=.05$.
With $u,w$ real column vectors put
$$
 A_\sigma=A-\eta\operatorname{diag}(1,\sigma)|A|
                               \operatorname{diag}(1,\sigma),
 \qquad b_w=w^t B w+\eta|w|^t|B||w| .
$$
If both $A_\sigma$ are positive definite for $\sigma=\pm1$,
$$
        |w^t F_* u|^2\le b_w\max_\sigma u^t A_\sigma^{-1}u .     \tag{2}
$$
To prove it take $q=F_*^t w$ and choose the sign product
of its components for $\sigma$. Then
$q^t A_\sigma q\le q^t A' q\le b_w$ and Cauchy gives (2).
Use only matrices passing the positivity test. Substituting
the previous exponential formulas into (2) and using (1)
after taking square roots gives two linear inequalities
in $s,\mathcal D$ for each pair of vectors.

## Finite proof

For each Ward row let $X_0,X$ be the derivative and the
four dimension coefficients divided by the observed
vertex, in row-major order as in [the construction](mix.py).
Divide the feasibility test by $v$, put $r=1/v$, and
use both inequalities in
$$
 |r-X_0-X\cdot\mathcal D|\le .2\,(r+|X_0|+|X|\cdot|\mathcal D|).
$$
Fix the four entry signs of $\mathcal D$. These and the
previous constraints are linear on the nonnegative vector
$(r,|\mathcal D_{00}|,\ldots,|\mathcal D_{11}|,s)$.
For each of 16 choices the [stored witnesses](witness.json)
supply four to seven inequalities and nonnegative multipliers.
The sum has strictly positive left coefficients and a strictly
negative right constant. Zero entries are covered as well.
[Minimum coefficients and right sides](dual.txt).

Run `python3 verify_dilation.py` here, standard library,
under one second. The [fraction checker](verify_dilation.py)
reads the decimal inputs exactly, checks the determinant
corners, logarithm bounds by the series for twice
$\operatorname{atanh}(1/3)$, chord endpoints by integer
powers, directional bounds by squaring and all 16 sums.
It does not need a linear programming package. This proof
begins at the printed inputs. The extraction and approximate
state calculations remain numerical.

To regenerate with NumPy and SciPy run
`python3 witness.py DIR/*_P0*vertex.npz` and
`python3 dilation.py DIR/*_P0*vertex.npz` using the
[two even input sets](MIX.md#reproduction), about five
seconds. The [search](witness.py) uses linear programming
only to find the multipliers. A [separate scan](dilation.txt)
using unrounded chords also finds infeasibility at 20%
Ward error with the radius-two interpolation and derivative.
No assumption of a definite sign for the unmeasured
dimension entries is made. Codex (GPT-6), 2026-12-19.
No independent review.
