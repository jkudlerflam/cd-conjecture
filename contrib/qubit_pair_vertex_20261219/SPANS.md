# Do two physical pair separations give the same two fields?

**[Proved, correction threshold on a specified set of
tensors.]** Use the [four windows and staggered pair
axes](README.md#two-pair-spans-in-the-same-windows) at
physical $d=2$. Ask whether replacing a distance-two
probe by a distance-three probe multiplies any separated
moment by a constant $r_B$ or $r_K$, depending solely
on the quadrature. Both signs are allowed. This is a
direct test of the common leading field within each
symmetry block. A common pair of fields could still
fail to form a single Gaussian vertex. And higher
operators, smearing, boundary effects and state errors
can all affect a test at finite distance.

## Exact fit

Group moments by the windows used, the geometry on
those windows and the choice of B or K at each of them.
Retain only even numbers of K by antiunitary symmetry.
A row with $m$ insertions contains $2^m$ observed
entries $y_j$, indexed by which spans are three.
Let $d_j=(d_{jB},d_{jK})$ count the distance-three B
and K insertions. For one shared real nonzero pair
$r_B,r_K$ and one unconstrained row amplitude $A$,
fit each entry to
$$
                   A r_B^{d_{jB}} r_K^{d_{jK}} .
$$
Minimize the largest relative change compared with
the observed nonzero $y_j$. Allow separate $A$ even
for reflected rows. No positivity condition on an
underlying state is imposed.

Below error one the signs must match. Try all four
sign choices once over the whole set of rows. If all
fail, error one is attained by zero amplitudes.
Otherwise write $x=(\log|r_B|,\log|r_K|)$. At
relative tolerance $e<1$ each row is feasible iff
the intervals for $\log|A|$ intersect, equivalently
$$
       \log|y_j/y_i|-(d_j-d_i)\cdot x
                           \le E=\log\frac{1+e}{1-e}
$$
for every ordered pair in it. At each direction
$d=d_j-d_i$ keep the largest absolute ratio $R_d$
across all rows.

By linear programming duality the minimum $E$ is the
largest weighted mean of $\log R_d$ with nonnegative
weights summing to one and weighted direction zero.
The primal is feasible at sufficiently large $E$ and
bounded below by the direction zero. A dual optimum
can use linearly independent columns $(1,d)$, since a
linear dependence would allow moving weights to the
boundary without loss. The possibilities are

* the zero direction alone,
* an opposite pair with weights proportional to the
  **other** direction's length,
* a triangle containing zero in its interior, with
  weights proportional to the three opposite absolute
  two-by-two determinants.

Use integer weights $w_d$ in these proportions. Compare
the geometric means $(\prod R_d^{w_d})^{1/\sum w_d}$
exactly by cross powers. Bisect the error rationally
using $(1+e)/(1-e)$ and the maximal geometric mean.
Only the reported witness $r_B,r_K$ uses floating
point optimization. A ratio is uninformative when its
quadrature is absent. Signs and relative thresholds
on very small entries can be sensitive to noise.

## Reproduction

Codex GPT-6, 2026-12-19. No independent review.
With Python 3.11, NumPy and SciPy run `python3 span_fit.py`
here in about a second. [Reducer and checks](span_fit.py)
include a known pair of amplitudes, conflicting signs
and an example requiring a three-direction dual witness.
The [validator](inspect_spans.py) accepts a selected CSV
or the fetched NPZ followed by its output CSV name.
It compares the hashes and distance-three means against
the [pair matrices](../qubit_pair_matrix_20261219/README.md)
and repeats every available distance-two comparison with
the earlier [mixed arrays](README.md#both-256-site-parities).
It reports both the common-amplitude tests and the neutral
product minimax for each span separately. A CSV column
index zero denotes identity. Indices 1–4 denote
$B_2,K_2,B_3,K_3$ at the first location, 5–8 at the
shifted location when present.

## 128 sites, even sector

**[Numerical.]** The 128-site pilot
`cd-pvspans-even128-20261219a` (Slurm 18108289)
completed with exit 0:0 on four CPUs in 9m10s.
The source and record hashes match, the distance-three
one-point discrepancy is below $2.4\,10^{-16}$, and
the shared distance-two entries agree exactly as saved.
The maximum absolute odd entry before imposing zero is
$4.0\,10^{-11}$ to two significant figures.
[313 even entries including identity](spans_even128.csv),
[fit output](spans_even128.txt).

The joint two-point and four-point fit needs a largest
relative correction of 0.584985% (rounded), with one
witness $r_B=-0.72414,r_K=1.13484$. With first and
third moments also included this rises to 1.22709%.
The negative sign for B and positive sign for K refer
to the specified physical quadratures and staggering.
The neutral product minimax ratio is 1.10823 on span
two and 1.11499 on span three.

For a held-out check choose witness ratios from the
two-point B and K rows separately. These give
$r_B=-0.72540607$ and $r_K=1.13751448$. Predict each
mixed-span four-point entry from its all-span-two
reference and the product of the relevant ratios.
Across the 120 nonreference entries the largest
$|\text{observed}/\text{predicted}-1|$ is below 1.012%.
Allowing a separate best normalization for each of the
eight rows gives maximum relative correction below
0.761%. The spans can be close to proportional without
obeying the Gaussian identities exactly.

Finally take $B_2+i\sqrt t K_2$ and
$B_3+i\sqrt t (r_B/r_K)K_3$, using the ratio rounded
to eight decimals. This aligns the two axes if the
common-amplitude model holds. Across all sixteen choices
of spans the 48 neutral identities give best product
ratio 1.115108 to within $10^{-6}$, with witness
$t=0.7868623$. This last optimization is conditional
on the specified alignment.

Run `python3 inspect_spans.py spans_even128.csv`
and `python3 predict.py spans_even128.csv` in
about one second each. The first two lines of the
fit output require the NPZ export. [Prediction script](predict.py)
and [output](predict_even128.txt).

## 256 sites, even sector

**[Numerical.]** The [even recipe](spans_even256.job.json)
ran as `cd-pvspans-even256-20261219a` (Slurm 18108294)
on eight CPUs in 29m12s, exit 0:0. Both checkpoint
hashes match. The largest discrepancies are
$1.05\,10^{-15}$ for the span-three means and
$1.48\,10^{-17}$ for the common span-two entries,
rounded up. The largest odd entry is below
$2.79\,10^{-11}$. Run the same two commands on
[the 3,281 even entries](spans_even256.csv).
[Fit output](spans_even256.txt) and
[held-out checks](predict_even256.txt).

With all 16 geometries the two- and four-point
correction is 0.22700%, and orders one through
four together need 0.29463%. Fitting only pairs
gives $r_B=-0.705498,r_K=1.120281$. Across the
1,920 held-out entries the largest anchored deviation
is 0.6084%, attained with four B insertions. With
two or four K insertions it stays below 0.331%
or 0.129%, respectively. Independent four-point
normalizations give worst relative correction
0.34814% for these same pair ratios. The 768
mixed neutral tests need product ratio 1.045710
at best, close to 1.044467 and 1.045277 for
the individual spans.

For the 0000 placement alone, refitting on its
own pairs, the largest anchored deviation falls from
1.01134% at 128 to 0.37045% at 256 sites (120 tests
at each size). The two- and four-point correction
falls from 0.58499% to 0.15275%, and the mixed
neutral ratio from 1.115108 to 1.023748. The span
ratios themselves change with size. This comparison
uses two filtered finite chains and supplies no
asymptotic rate or control of truncation error.

## 256 sites, odd sector

**[Numerical.]** The [odd recipe](spans_odd256.job.json)
ran as `cd-pvspans-odd256-20261219a` (Slurm 18108295)
on eight CPUs in 32m29s, exit 0:0. Both checkpoint
hashes match and the span-three means and overlapping
span-two entries agree within $4.1\,10^{-16}$ and
$1.2\,10^{-17}$ respectively. The largest odd entry
is below $1.13\,10^{-11}$. Use the same commands
on [the 3,281 even moments](spans_odd256.csv) of
this odd state. [Fit output](spans_odd256.txt) and
[predictions](predict_odd256.txt).

The joint two- and four-point correction is 0.20528%
for all geometries and 0.13020% on placement 0000.
Including orders one and three gives 0.27432% and
0.22668%. The full pair-only fit
$r_B=-0.706536,r_K=1.120890$ has maximum anchored
four-point deviation 0.51059% to the quoted precision
over the 1,920 held-out entries. With the aligned
axes the mixed neutral product ratio is 1.042392
across all placements. The two individual spans
give 1.040413 and 1.041746.

## One calibration across both parity sectors

**[Numerical.]** Require common $r_B,r_K$ across
both 256-site states, still allowing separate free
row amplitudes for each state. The least relative
correction is 0.302775% for the two- and four-point
problem and 0.354655% for the entire 624-row problem
(rounded). Calibrating each quadrature separately
on pairs from both states gives
$r_B=-0.7059966344,\ r_K=1.120498836$. The maximum
anchored relative deviations on the 3,840 held-out
four-point entries are as follows. Each prediction
uses the observed all-span-two reference in its
own row.

| Ratios from pairs in | Even target | Odd target |
|---|---:|---:|
| Even | 0.60838% | 0.54655% |
| Odd | 1.19116% | 0.51059% |
| Both | 0.88899% | 0.40452% |

With common alignment $r_B/r_K$ rounded to
$-0.63007351$ and **one** positive $t$ shared
across all 1,536 neutral tests, the best product
ratio is 1.070825 within $10^{-6}$, with witness
$t=0.7085051$. Thus the small calibration errors
across parities coexist with a larger discrepancy
in the neutral identities. This is a test of
filtered moments of the saved finite states.
The rows overlap extensively and supply no
independent-sample errors.

Run [the comparison](parities.py) here with
`python3 parities.py` in about one second.
[Output](parities.txt).
