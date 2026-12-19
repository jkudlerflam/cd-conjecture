# One current basis for the two 256-site parities

**[Computer-assisted proof on finite data.]** Use the
[seven-array problem](SEVEN.md) on **both** open 256-site
four-term qubit states, requiring the **same** $G,D$
and hence the same transport $T=DG^{-1}$ throughout.
Allow separate corrected derivative inputs $U,V$ in
each state. The common error budget is the maximum
of fourteen relative Frobenius errors. The infimum obeys
$$
             .02947377 < \epsilon_* < .02947378 .
$$
The price of sharing is under .000435 above the larger
[individual optimum](SEVEN.md). A witness has four
simple speeds, one of each sign in each of the magnitude
intervals $(.060,.061)$ and $(.305,.306)$. No
reciprocity or zero-block assumption enters the lower
bound. The two states have different endpoint covariances,
held fixed in their respective vertex designs.

The maximum error of the common witness on the first
derivative pair is under 1.404%. Its largest errors
come from the second derivative triples and the energy
and flux vertices. This is a fit to all targets, with
a different objective from [predicting flux with no flux
fit](WICK_FOUR.md). The finite result tests a shared
local current description. It neither proves microscopic
closure nor determines a Virasoro central charge.

## Lower bound

Use a single twenty-component $\theta=(g,d)$ for
the independent entries of the two real symmetric
forms. At the lower threshold $\epsilon$ sum the
two [quadratic lower bounds](SEVEN_LOWER.md), with
separate multipliers and one set of fourteen positive
weights. The sum must be nonpositive on every feasible
point. Let $s=\ell^t(\theta-\theta_0)$ for the
[stored proposals](parities.json). Here $\ell=(0,\eta)$.

First use just the even flux design $L$ and target $f$.
Write $M=L^t L,\ d_*=M^{-1}L^t f$, and denote the last
ten entries of $\theta_0$ by $d_0$. Every feasible $d$
satisfies
$$
 |s|\le|\eta^t(d_*-d_0)|+
   \sqrt{(\epsilon^2\|f\|^2-\|Ld_*-f\|^2)\,\eta^t M^{-1}\eta}
 < .005
$$
by orthogonal projection and Cauchy–Schwarz. The Gram
is positive definite by the [separate certificate](seven.py).

Cover each sign of $s$ with the six intervals in
$10^6|s|$ between consecutive entries of
$(0,10,70,500,1500,3000,5000)$. The first four tests use
the previous multipliers at $\theta_0$ shifted by a
stored direction times the sign of $s$ and respectively
$(0,10,80,360)\,10^{-6}$.

For the other two intervals the multipliers can still
be arbitrary. To specify the ones used, let $M_i(t)$
be the five block rows of
$$
 \begin{pmatrix}
 D&0&0\\-G&0&0\\0&D&0\\0&-G&D\\0&0&-G
 \end{pmatrix}
$$
at a proposal $t=(g,d)$. Use the two stored proposals
$t_0,t_1$ for that interval. For negative $s$ reverse
the sign of entries of $G$ in the off-diagonal two-by-two
blocks and of $D$ in the two diagonal blocks in these
proposals only. With the same $c_i$ as in the quadratic
bound form the three multipliers by block columns of
$$
  \left(\sum_i Z_i M_i(t_0)\right)
  \left(\sum_{j=0}^1\sum_i M_i(t_j)^t M_i(t_j)/c_i\right)^{-1}.
$$
Mix these with the original multipliers at $\theta_0$
in ratio 21 to 4. The proposals were located numerically
by allowing a second auxiliary direction in least squares.
Their validity follows directly from the bilinear
identities for arbitrary multipliers.

On all twelve slices the quadratic restricted to the
nineteen remaining coordinates has positive definite
quadratic part by leading minors. Its minimum there is
a concave quadratic in $s$ with strictly positive values
at both endpoints. This contradicts feasibility and
excludes slightly larger budgets by the strict margins.

## Upper bound and reproduction

Use $\theta_0$ and the separate weighted projections
for the derivatives. The [verifier](parities.py) checks
all fourteen residuals, positivity and the determinant
signs bracketing all four speeds with 192-bit balls.
Run here in a few seconds with [these dependencies](requirements.txt)
and one BLAS thread.

    python3 seven.py
    python3 seven_lower.py
    python3 parities.py

See the [witness errors and slice margins](parities.txt).
Codex GPT-6, 2026-12-19. No independent review.
Including the even 128-site state as well raises the
[shared threshold](LENGTHS.md) to 4.38823%.
