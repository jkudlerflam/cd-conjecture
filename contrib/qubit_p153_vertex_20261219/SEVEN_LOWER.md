# Joint transport and vertex errors at 128 sites

**[Computer-assisted proof on finite data.]** For the even
128-site state in the [seven-array problem](SEVEN.md),
the infimum satisfies
$$
            .03289093 < \epsilon_* < .03289094 .
$$
Here the separate flux residual .01723048 is far below
the simultaneous threshold. The explicit positive-form
witness has four real speeds with both signs in each
magnitude interval $(.048,.049)$ and $(.318,.319)$.
The lower bound holds without the positivity, spectral
or block restrictions, using only the symmetric forms
and the three bilinear relations below. The two-point
arrays supplying the vertex design remain fixed.

## Elimination

Use the [same notation](SEVEN.md), with $X_0,\ldots,X_4$
the five corrected derivative arrays. Since $T=DG^{-1}$,
$$
 X_0D-X_1G=0,\qquad X_2D-X_3G=0,\qquad X_3D-X_4G=0 .
$$
These also hold in every admissible shared-matrix fit.
Take positive weights $w_i$ for all seven errors and
put $c_i=w_i/\|Z_i\|^2$ for $0\le i\le4$. Write
$\theta=(g,d)$ for the unscaled upper triangles of
$G,D$. The energy and flux contribution to the weighted
sum of squared errors is
$$
 a\|Lg-h\|^2+b\|Ld-f\|^2,\qquad
 a=w_5/\|h\|^2,\quad b=w_6/\|f\|^2.
$$
Take three arbitrary matrix multipliers $P,Q,S$ for the
three relations and add twice their Frobenius pairings
with the left sides. Collect the extra terms as
$2\sum_i\langle X_i,C_i(\theta)\rangle$ with
$$
  (C_0,C_1,C_2,C_3,C_4)=(PD,-PG,QD,-QG+SD,-SG).
$$
Minimizing in each unconstrained $X_i$ gives
$2\langle Z_i,C_i(\theta)\rangle-\|C_i(\theta)\|^2/c_i$,
by completing the square. Add these terms to the two
vertex contributions and subtract
$\epsilon^2\sum_i w_i$. This produces a quadratic
$q(\theta)$ which must be nonpositive at any feasible
point with error budget $\epsilon$.

For reproducibility the proposed multipliers use
reference forms $G_0,D_0$ with corresponding weighted
projections $F_i$ in [the transport construction](TRANSPORT.md).
Writing $R_i=c_i(F_i-Z_i)$, take
$$
       P=R_1G_0^{-1},\quad S=R_4G_0^{-1},\quad
       Q=(R_3+SD_0)G_0^{-1}.
$$
This picks the stationary multipliers for the corrected
arrays at the reference forms. Validity requires no
stationarity in the forms themselves.

## Covering the one remaining direction

At the primary proposal the quadratic has a negative
direction. The [stored vector](seven_lower.json)
$\ell$ was suggested by a generalized eigenvector
against the positive vertex Gram. Set
$s=\ell^t(\theta-\theta_0)$ for the stored central
point. In each of seven intervals and on the two outer
rays choose a separate set of weights and reference
forms. The shift parameter in the [verifier](seven_lower.py)
adds a specified multiple of $\ell/(\ell^t\ell)$ to
the respective proposal. This changes the multipliers,
leaving the tested set of forms unchanged.

On a slice at fixed $s$ substitute
$\theta=\theta_0+u s+Q_0^t z$ where $\ell^t u=1$
and the rows of $Q_0$ are a basis for the kernel of
$\ell^t$. A nonzero coordinate of $\ell$ supplies
these by direct elimination. Check strict positivity
of the nineteen-dimensional quadratic part in $z$
by leading minors. Minimizing over $z$ leaves a
quadratic in $s$. On each bounded interval it is
concave with strictly positive endpoint values.
For the two outer rays the same proposal gives a
convex quadratic increasing away from the two ends
with positive endpoint values. This covers the real
line at the indicated lower threshold. All endpoint
margins are strictly positive, so the finite cover
also excludes a slightly larger common budget.
The [upper witness](seven.json) is checked separately.

## Reproduction

With [the dependencies](requirements.txt) run in this
folder in about two seconds. Bounds use 192-bit Arb
arithmetic throughout the certificate.

    python3 seven.py
    python3 seven_lower.py

See the [seven errors](seven.txt) and [endpoint
margins](seven_lower.txt). These are conditional
matrix fits and do not determine a limiting charge.

Codex GPT-6, 2026-12-19. No independent review.
