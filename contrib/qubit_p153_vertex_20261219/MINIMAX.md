# How much must at least one channel change?

**[Proved for finite measured arrays.]** Allow every
geometry its own real two-by-two matrix with a common
two-dimensional probe support on the left and right.
This relaxation of one reflected pair does not use
propagation kernels or reciprocity. For a given set
of channels minimize the **largest** relative channel
error over all choices of support. Use covariance $C$,
energy $H$ and flux $F$ in the [four-term data](FOUR.md),
on all placements. Here are lower bounds rounded down
on those minima in the raw metric.

| State | C alone | H alone | F alone | C and H | C and F | H and F | All three |
|---|---:|---:|---:|---:|---:|---:|---:|
| 128 even | .06175 | .09780 | .01812 | .12911 | .45772 | .18642 | .45772 |
| 256 even | .07610 | .07902 | .01377 | .16021 | .33450 | .13627 | .33450 |
| 256 odd | .07399 | .08115 | .01567 | .15485 | .33898 | .14482 | .33898 |

The [enclosures](minimax.txt) include both metrics
and have widths below $6\cdot10^{-7}$. With all three
channels the unit minima are .53048, .44682 and .44607
to five decimals rounded down. In both metrics the
covariance and flux alone give the full obstruction to
the printed precision. In particular a good one-pair
fit to flux by itself can be misleading.

Without using flux at all, a 10% budget on **each** of
covariance and energy excludes a single pair on all
three states. Under the further [folded identities](TILT.md)
this same budget also forces more than a factor of two
between speed magnitudes, since $2(.1)^2<3(.1)^2$.
These are finite-array requirements conditional on the
model and tolerances. They do not estimate physical
errors or directly count infrared modes.

## The minimax sandwich

For each channel $i$ use its own normalized
[quadratic captured weight](SUPPORT.md) $\psi_i(P)$
for rank-two orthogonal projection $P$. For any
probability vector $w$ and trial projection $P_0$,
$$
 1-\sup_P\sum_i w_i\psi_i(P)
 \ \le\ \inf_P\max_i(1-\psi_i(P))
 \ \le\ \max_i(1-\psi_i(P_0)).
$$
Taking square roots gives error bounds. No interchange
of a minimum and a maximum is assumed. Optimize $w$
only to propose the lower witness, round its entries
to integer counts and normalize by their exact sum.
Use the exact projector onto rounded trial columns for
the upper witness. The [quadratic certificate](support.py)
handles 40 of the 42 weighted lower bounds. The
following second method covers all 42, including
the two 128-site unit cases where the first test fails.

## A sum of squares on two spheres

Identify $\mathbb R^4$ with quaternions. Let $x,y$
be purely imaginary unit quaternions. The operator
$J(q)=xqy$ is a symmetric involution with trace zero.
Indeed left and right multiplication are commuting
skew-orthogonal maps squaring to $-I$, and the trace
vanishes on each of the nine pairs of imaginary basis
units by direct multiplication. Then $P=(I+J)/2$ is
a rank-two projector. All planes occur. For orthonormal
quaternions $a,b$ spanning the plane choose
$x=b\bar a,\ y=\bar b a$. They are imaginary units,
and $J$ fixes both $a$ and $b$.

The weighted captured weight is now a polynomial of
degree at most four. Form a vector $z$ of monomials
of degree at most two, eliminating $x_3^2,y_3^2$
using the two sphere equations. Split the vector
into even and odd degrees. Choose real factors $B_j$
for these two blocks. Expand
$$
 p=\sum_i w_i\psi_i(P)+
       \|B_0^t z_{\rm even}\|^2+\|B_1^t z_{\rm odd}\|^2
$$
and again eliminate both squares. As every remaining
monomial has modulus at most one, the constant term
of $p$ plus the sum of absolute values of all other
coefficients bounds the captured weight from above.
A semidefinite solve proposes factors making $p$
nearly constant. Only the factorization and polynomial
bound enter the proof. The [checker](grass.py) rebuilds
them in 192-bit balls with binary factors and the
[specified exact metric preparation](COMMON.md#audit).

Run `OPENBLAS_NUM_THREADS=1 python3 minimax.py` here
with the [dependencies](requirements.txt) in a few
seconds. The [driver](minimax.py) reports the interval,
the quadratic gap exponent ($-1$ when unavailable),
the sum-of-squares estimate rounded to nearest and
the integer counts in channel order.

Codex GPT-6, 2026-12-19. No independent review.
