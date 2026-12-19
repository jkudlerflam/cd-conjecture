# A phase and two currents from four separated qubit windows

**[Proved conditional identities, measurement plan.]** For
the [four-term qubit](../qubit_pair_matrix_20261219/README.md)
with the same whole-field open ends, ask if the two staggered
blocks are the two quadratures of one Gaussian vertex. Keep
the literal one-site translation-invariant nearest-neighbor
bulk couplings $(19/32,13/32,1,-1.783)$ in the physical
$XY,YX,ZZ,Z$ basis at $d=2$. This addresses
[operator identification](../qubit_ir_cft_team_20261123/TODO.md).
Even a successful test would leave the compactification lattice,
the locking coefficients and the Virasoro central charge open.

## Conditional identities

At site center $j$ use
$$
 P=b_{j-1}b_{j+1},\quad b=(X+iY)/2,\quad
 B=(-1)^{j-1}(P+P^\dagger),\quad
 K=-i(-1)^{j-1}(P-P^\dagger).
$$
Use the smooth [currents](../qubit_current_moments_20261219/ops.py)
$K_1$ (nearest-neighbor hopping averaged on both sides) and
$D_2=(X_{j-1}Y_{j+1}-Y_{j-1}X_{j+1})/2$.
$B$ is even and the other three odd under the physical
antiunitary $(\prod_{j\ \mathrm{odd}}Z_j)\mathcal K$
with $\mathcal K$ complex conjugation. Operators in distinct
windows commute. Assume odd moments under this symmetry vanish.

At four distinct points suppose
$$
 V_i=B_i+i\sqrt{t}\,K_i=a_i\exp[i(\Phi_i+\Psi)],\qquad t>0.
$$
Allow arbitrary nonzero real amplitudes $a_i$ and an independent
common random phase $\Psi$ with an even distribution, pinned or
uniform included. The $\Phi_i$ and currents $J_a$ at the other
points are jointly centered real Gaussian, with **arbitrary**
covariance including multiple fields and boundary images.
It suffices that these formulas describe the separated moments.
The following use **full** pair and vertex moments. Subtracting a
boundary-induced mean from $B$ would generally invalidate them.

Write $u_{ij}=\langle B_iB_j\rangle$, $v_{ij}=\langle K_iK_j\rangle$,
$G_{ij}=u_{ij}+t v_{ij}=\langle V_i\bar V_j\rangle$.
For any of the three splits $ij|kl$ put
$F_{ij|kl}=\langle V_iV_j\bar V_k\bar V_l\rangle$. Then
$$
       F_{ij|kl}G_{ij}G_{kl}=G_{ik}G_{il}G_{jk}G_{jl}.       \tag{1}
$$
Indeed any neutral product with signs $s_i=\pm1$ has expectation
$\prod_i a_i$ times $\exp(-\operatorname{Var}(\sum_i s_i\Phi_i)/2)$.
Expanding the variances gives (1), including signs of amplitudes.
$F$ is a quadratic in $t$ from the zero, two and four $K$ terms.

For either current at a remaining point put
$$
 D_a^{ij}=\langle J_a(K_iB_j-B_iK_j)\rangle,\qquad
 X_a^{ij}=\sqrt t\,D_a^{ij}/G_{ij}.
$$
With three ordered points $i,j,k$ and a fourth for $a$,
$$
                 X_a^{ij}+X_a^{jk}+X_a^{ki}=0.              \tag{2}
$$
With two points $i,j$ and two others for currents $a,b$, put
$C_{ab}=\langle J_aJ_b\rangle$,
$H_u=\langle J_aJ_b B_i B_j\rangle-C_{ab}u_{ij}$,
and define $H_v$ the same way with $K$. Then
$$
            (H_u+tH_v)G_{ij}+t D_a^{ij}D_b^{ij}=0.          \tag{3}
$$
To prove both, differentiate the joint Gaussian generating
function with phase insertion $i(\Phi_i-\Phi_j)$.
After division by $G_{ij}$ the first derivative is
$i\operatorname{Cov}(J_a,\Phi_i-\Phi_j)=iX_a^{ij}$, so
differences telescope. The second derivative gives
$C_{ab}-X_a^{ij}X_b^{ij}$. The common angle cancels.
All three tests use **one** $t$ per state. Only (2) and (3)
need a current hypothesis. If the common angle is uniform,
$u_{ij}=t v_{ij}$ provides a separate stronger check, by
averaging $V_iV_j$ over that angle.

## Filtering and finite sizes

These are exact point identities. Treat them as leading
large-distance predictions only if the filtered moments approach
the corresponding point values up to errors small on their natural
scales. If pointwise errors are uniform on the filter supports
in scaled coordinates, the scaled leading functions are continuous
at the separated centers, the positive filters have unit mass and
diameter $o(L)$, and unwanted carriers are negligible after
filtering, this follows by bounding the weighted error by its
supremum plus the modulus of continuity. At finite sizes smearing
can violate (1)–(3). A fixed-width filter does not guarantee the
unwanted-carrier assumption asymptotically. The uniform-angle
two-point identity alone survives arbitrary identical linear
averaging of both quadratures when the point identification holds.

Choose a ten-point box on half-integers $-4.5$ through $4.5$,
all weights one except the outermost on each side, set to
$-\sin(4f)/(2\sin(f/2)\cos(4.5 f))$ for $f=5\pi/24$.
Normalize and convolve three copies. Its Fourier transform has
at least a triple zero at $f$ since the inner eight points
sum to $\sin(4f)/\sin(f/2)$ there. This choice uses the
[earlier peak positions](../qubit_pair_matrix_20261219/peaks.txt)
near $0.792\pi$ before staggering. The filter has rms width
4.816 sites, full span 27 sites. At 128 use centers
$(2,6,10,14)L/16$ in the coordinate $j+1/2$.
At 256 additionally allow each independent replacement by
$(3,7,9,13)L/16$ respectively. Even the nearest supports
including both ends of each operator are disjoint.

## Planned comparison and reproduction

Use the even state at each length and the odd state at 256
separately. In addition to the spread of $u/v$, minimize the
maximum absolute log discrepancy of (1) among all three splits
and available geometries on positive products, testing all $t>0$.
At that calibration report (2) and (3) with residuals divided
by the sum of absolute terms in each equation, treating
$(H_u+tH_v)G$ as one term in (3). Inspect small denominators.
These deterministic comparisons are sensitive to corrections
and to errors in the approximate finite states.

[Contraction](mixed.py), [direct test](test_mixed.py),
[test output](test_mixed.txt). With Python 3.11+, NumPy and SciPy
run `python3 test_mixed.py` here in a few seconds.
It checks all 2,025 entries at each parity on random 16-site
states and measures sampled filter leakage. Use the
[IAS driver](../../tools/typhon/README.md) with fresh names
and [even 128](even128.job.json), [even 256](even256.job.json)
and [odd 256](odd256.job.json) recipes on the named read-only
checkpoints. Codex GPT-6, 2026-12-19. No independent review.

## Global search over the relative normalization

[Calibration](calibrate.py) forms the quartics $P_r(t),Q_r(t)$
on the left and right of (1) for every row $r$. On the domain
where all products are positive, minimize
$$
           \lambda=\max_r\max\{P_r/Q_r,Q_r/P_r\}.
$$
Its logarithm is the maximum absolute log discrepancy. The input
numbers are the exact binary64 observations, with the symmetry-odd
terms set to zero. Inference from approximate states remains numerical.

For $z=t/(1+t)$, multiplying a quartic $\sum_k c_k t^k$
by $(1-z)^4$ gives Bernstein coefficients $c_k/{4\choose k}$.
Clear a common positive denominator for both rows in a pair.
At each bisection de Casteljau averages with weights $1/2,1/2$,
scaling all outputs by 16 to keep integers. The nonnegative
Bernstein basis sums to one, so nonpositive coefficients of $P_r$
or $Q_r$ exclude a positive solution on that whole interval.
For a target $s$, nonpositive coefficients of $sP_r-Q_r$ or
$sQ_r-P_r$ exclude a strictly better fit than $s$.
Take $s$ equal to the best feasible midpoint value minus $10^{-9}$.
It can only decrease during the search, so exclusions remain valid.
Subdivision until all intervals are excluded, or an upper bound
within $10^{-9}$ of one, proves a bracket of width $10^{-9}$
for the infimum. Abort explicitly at the node or depth limit.
The returned midpoint supplies a feasible calibration, without
a uniqueness or precision guarantee on $t$ itself.

[Current residuals](response.py) and [synthetic check](test_phase.py).
Run `python3 test_phase.py` here in under a second with NumPy.
[Output](test_phase.txt). Test an analytic minimax example
and direct Gaussian characteristic functions for a pinned
phase and a common random sign times 0.61 radians. After a
20% change in just the four-$B$ moment, reoptimizing the
calibration still requires $\lambda>1.047$ and $1.134$
respectively on these synthetic examples.

## Even 128

**[Numerical, certified optimization on the printed data.]**
The run `cd-pvmixed-even128-20261219a` (Slurm 18108131)
completed with exit 0:0 in 5m04s on four CPUs.
Both checkpoint hashes agree with the [pair matrices](../qubit_pair_matrix_20261219/README.md).
The filtered means agree within $3.8\,10^{-11}$.
The largest symmetry-odd entry is $1.4\,10^{-10}$ in
absolute value, before imposing zero. This alone gives
no error bound on the retained even entries.

[Computed statistics](even128.txt),
[144 selected moments](even128.csv). With Python and NumPy
run `python3 inspect_phase.py even128.csv` in under a second.
To regenerate, place the fetched NPZ path before the CSV.
[The script](inspect_phase.py) checks both input hashes,
compares the pair means and checks that the selected entries
reproduce the neutral polynomials and current tests. A zero
index denotes identity. Each group of four indices denotes
$B,K,K_1,D_2$ at a window. Use 1–4 for the original position
and 5–8 for a shifted one if available.

For this one geometry $u/v$ spans 0.68534–0.73794.
The neutral product minimax witness has $t=0.784803876$,
with $1.10822874<\inf\lambda<1.10822875$. In particular
the measured neutral products cannot all match exactly
at any calibration. This is a product discrepancy.
For example, allowing each measured $F,G$ at a fixed $t$
a change up to $\epsilon<1$ times its absolute value,
one needs
$$
        \inf\lambda\le (1+\epsilon)^3/(1-\epsilon)^4.
$$
Both sides of (1) must be positive here since every $u,v$
is positive, so zero or negative $F$ cannot help. At most
three numerator and four denominator factors vary in one
direction, four and three in the other. The displayed
bound is the larger. It requires some change above 1.466%,
an example of how much smaller a moment error can be than
an error in the product ratio.

At the witness, the four $D_2$ cycles have absolute
residuals 0.0086–0.0121, with sums of absolute terms
0.00213–0.0148. The $K_1$ cycles give 0.153–0.709, on
sums only 0.0000277–0.000354. For two $D_2$ insertions
the four placements with the vertex pair at $(0,2),(0,3),
(1,2),(1,3)$ have residuals below 0.027, while $(0,1)$
and $(2,3)$ give 1 (terms of the same sign). Here positions
start at zero. For two $K_1$ insertions all six residuals
exceed 0.9998. The $tD_aD_b$ terms in that case are
below $2.1\,10^{-15}$ in magnitude. A small leading
overlap can make such a test uninformative. These results
neither establish nor exclude a scaling-limit Gaussian
phase or a relevant locking operator.

## Both 256-site parities

**[Numerical, rational optimization on observed moments.]**
Each 256-site state uses all sixteen placements, hence
48 neutral identities and 64 cycles per current. The
computations were read-only on the archived four-term
states. Both allocations had eight CPUs and exit
code 0:0.

| Typhon run | Slurm | Time | Selected moments | Contraction and fit |
|---|---:|---:|---|---|
| cd-pvmixed-even256-20261219a | 18108142 | 32m26s | [even 256](even256.csv) | [output](even256.txt) |
| cd-pvmixed-odd256-20261219a | 18108143 | 29m35s | [odd 256](odd256.csv) | [output](odd256.txt) |

Both tensor and record hashes match the corresponding
[pair measurements](../qubit_pair_matrix_20261219/README.md).
The filtered means agree to within $2.5\,10^{-11}$ and
the largest absolute symmetry-odd term is below that
threshold, before imposing the symmetry. Each CSV retains
1,432 moments. The same [inspection script](inspect_phase.py)
as at 128 reads each CSV or validates and exports the
fetched array. Use Python 3.11 with NumPy and run
`python3 compare.py even128.csv even256.csv odd256.csv`
in under one second. [Comparison code](compare.py),
[output](compare.txt).

| State or joint constraint | Witness $t$ | Best worst ratio $\lambda$ | Some $F,G$ correction above |
|---|---:|---:|---:|
| Even 128 | .784804 | 1.10822875 | 1.466% |
| Even 256 | .702201 | 1.04446695 | .621% |
| Odd 256 | .551164 | 1.04041340 | .565% |
| Both 256, shared $t$ | .706487 | 1.06226828 | .862% |
| All three, shared $t$ | .717523 | 1.11041282 | 1.494% |

The ratios are quoted to within $10^{-8}$, including
subdivision tolerance. The last column uses the earlier
seven-factor bound since all measured $u,v$ are positive.
At just the original 0000 placement the 256 ratios are
1.022069 and 1.024092 respectively. Even the largest
of the individually calibrated ratios among the sixteen
placements is below 1.036 in each parity. Thus at these
sizes neutral products agree better at 256 under this
test. The optimizing calibrations vary considerably.
Neither parity-independent normalization nor approach
to an exact point identity is established.

At the per-state witnesses, all $D_2$ cycle residuals
are below 0.00581 even and 0.00618 odd. The $K_1$
medians are 0.0891 and 0.0963 on smaller signals.
For two $D_2$ insertions the vertex pair **across**
the middle cut gives median residuals 0.00695 and
0.00975, maxima 0.03792 and 0.05075. For the two
vertices on the **same** side the medians are 0.505
and 0.516, maxima one. The same-side median absolute
term sums are only about $2\,10^{-13}$ versus
$1.3$–$1.4\,10^{-12}$ across. The two-$K_1$ residuals
have median one in both parities. This is mixed evidence
for the derivative identities. A numerical floor on the
even signal cannot be inferred from a vanishing odd
channel.

## Two pair spans in the same windows

The [additional contraction](spans.py) reuses the
[window driver](mixed.py), with the two currents
replaced by $B_3=-i(-1)^b(P_3-P_3^\dagger)$ and
$K_3=(-1)^b(P_3+P_3^\dagger)$, $P_3=b_b b_{b+3}$
with starting site $b$. The odd separation changes
the antiunitary sign, so this ordering retains the
even and odd quadrature convention. For a filter
weight at site $j$ average spans starting at $j-2$
and $j-1$, each with its own staggering. This keeps
the center fixed. The four supports remain disjoint.

Run `python3 test_spans.py` here with NumPy and
SciPy in under a second. The [dense six-site test](test_spans.py)
compares the entire 6,561-entry result on random
24-site states in each parity. [Output](test_spans.txt).
The read-only recipes for [128](spans_even128.job.json),
[256 even](spans_even256.job.json) and
[256 odd](spans_odd256.job.json) use the original
three checkpoints.

A [separate rotation analysis](ROTATIONS.md) fits the
even tensors before Gaussian factorization and tests
the nonzero one-point functions under the common-phase
Gaussian assumption.

The [common-amplitude test](SPANS.md) determines
the least relative correction to make those two
physical spans proportional in each quadrature,
allowing an arbitrary separated moment on every row.
