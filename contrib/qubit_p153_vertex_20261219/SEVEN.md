# Seven simultaneous array corrections in a common current basis

**[Computer-assisted proof on finite data.]** On each
256-site parity state of the four-term qubit at field
1.783, the smallest common error budget for the five
[transport arrays](TRANSPORT.md), energy and flux is
**exactly the separate symmetric flux residual**.
Each state has its own matrix. A joint fit can retain
the unique least-squares flux form and fit every other
array strictly better.

| State | Optimal budget | Largest of six other witness errors | Slow witness magnitudes | Fast witness magnitudes |
|---|---:|---:|---|---|
| 256 even | .02903912974–.02903912975 | .027869 | (.060,.061) | (.305,.306) |
| 256 odd | .02828147709–.02828147710 | .028240 | (.063,.064) | (.304,.305) |

These results concern fitting. The [independent flux
prediction](WICK_FOUR.md) has larger error because it
uses an energy fit and transport inputs determined
without reference to flux. The simultaneous fit uses
all seven targets. No implication for a thermodynamic
charge or a bound on systematic errors is claimed.

## Precise question

Keep the widest derivative filter and the original
degree-zero [middle filters](WICK_FOUR.md). Use the
archived binary64 rows as given, with the two
endpoint-to-middle covariance arrays held **fixed**.
Write $\mathcal L(C)$ for the stack of $A_y C B_y^t$
over the three middle geometries in [the Gaussian
test](WICK.md), and denote its two targets by $H,F$.
For the derivative targets use $Z=(A,B,R,P,Q)$ of
the five-array test, with separate notation from
the two endpoint covariances. The predictions are
$$
 (U,UT,V,VT,VT^2,\mathcal L(G),\mathcal L(D)),\qquad
        G=G^t\succ0,\quad D=D^t,\quad T=DG^{-1}.
$$
Require two positive and two negative signed speeds.
Minimize the maximum of the seven Frobenius errors
relative to the individual target norms. There is no
matching assumption on the boundary reflection matrix.
The relation between $D,G$ and $T$ is necessary for the
[local four-current identification](WICK_JOINT.md).
The simultaneous diagonalization in the Gaussian test
makes it sufficient at the level of the forms and
transport matrix. This need not realize all corrected
arrays in a single lattice state or continuum kernel.

## Certificate

Vectorize $\mathcal L$ on the ten independent symmetric
entries as a matrix $L$ and flatten $F$ as $f$. The
Gram determinant is strictly positive. Thus every fit
costs at least
$$
 \epsilon_F=\|L d_*-f\|/\|f\|,\qquad
            d_*=(L^t L)^{-1}L^t f.
$$
Use exactly this $D_*$, the [proposed positive form](seven.json)
and $T=D_*G^{-1}$. The first five targets use the explicit
weighted projections of [the five-array construction](TRANSPORT.md).
Take $\mathcal L(G)$ as the sixth. The [verifier](seven.py)
checks strict positivity of $G$ by leading minors, and
that **all six errors are strictly below** $\epsilon_F$.
At both signs of the four listed speed endpoints, the
signs of $\det(D_*-xG)$ in increasing magnitude order are
$+,-,-,+$. The four roots therefore have the required
signs and are simple. No approximation of $d_*$ by a
rounded flux form is required.

## Reproduction

With [the dependencies](requirements.txt) and one BLAS
thread, run here in about one second.

    python3 seven.py

The [output](seven.txt) includes a feasible 128-site point
at .0328910. The verifier reconstructs the rational
middle filters by integer convolution and applies
$2\pi L_{\rm sites}^4$ to the two vertex tables with
192-bit balls. It checks agreement with the numerical
filter code. Proposals came from weighted least squares
with an outer simplex optimization over relative errors,
keeping the flux optimum fixed at 256. The search is
unneeded to verify the certificate.

Codex GPT-6, 2026-12-19. No independent review.
At 128 sites a [bilinear lower certificate](SEVEN_LOWER.md)
locates the actual simultaneous threshold between
.03289093 and .03289094.
