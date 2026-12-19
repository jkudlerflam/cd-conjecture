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
