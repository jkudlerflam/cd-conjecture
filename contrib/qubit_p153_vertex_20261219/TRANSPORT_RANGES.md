# Which signed speeds can a nearly optimal transport fit have?

**[Computer-assisted proof on finite arrays.]** Impose the
[five-array equations](TRANSPORT.md) on the widest filters
of the four-term qubit chain. Every real matrix $T$ meeting
a listed error budget has one simple real eigenvalue of
each sign in **each** listed magnitude interval. These
budgets are all attainable. No reciprocity or conditioning
assumption on $T$ enters.

| Open state | Budget | Slow magnitude | Fast magnitude |
|---|---:|---|---|
| 128 even | .01046636 | (.05096,.05429) | (.30834,.30856) |
| 256 even | .00911158 | (.05672,.05688) | (.29724,.29731) |
| 256 odd | .00911261 | (.05806,.05815) | (.29566,.29570) |
| Both 256, one $T$ | .01238176 | (.05850,.05862) | (.29538,.29546) |
| 256 even | .010 | (.03376,.09025) | (.28652,.30903) |
| 256 odd | .010 | (.03612,.08897) | (.28503,.30730) |
| Both 256, one $T$ | .0125 | (.04538,.07444) | (.28747,.30395) |

Thus even allowing different matrices, both parities
cannot simultaneously keep their individual near-optimal
errors in the first part of the table and share even
one signed eigenvalue. The shared fit at 1.25% forces
a fast-to-slow ratio above 3.86. The tightest enclosures
describe the optimization problem. They are not physical
uncertainties on the limiting velocities.

## A matrix inequality retaining all five inputs

Take the shift $Y$ and constant $c=J(F)-\|N\|_F^2$
from the [rank certificate](TRANSPORT.md), and write
$G=Y^t Y$. Set
$$
 Z_T=\binom{-rT}{I},\qquad
 P_T=Z_T(Z_T^t Z_T)^{-1}Z_T^t .
$$
Every feasible $H(X)$ annihilates $Z_T$. Hence
$\epsilon^2\ge c+\|Y P_T\|_F^2=c+\operatorname{tr}(G P_T)$.
For **any** real four-by-eight $M=[C\ D]$ use a lower
bound $\ell$ on the sum of the four smallest eigenvalues
of $G-M^t M$. Since $P_T$ is a rank-four projection,
$$
 \delta=\epsilon^2-c-\ell \ \ge\ \|M P_T\|_F^2 .
$$
Applying the operator bound to $Z_T u$ for every $u$
therefore gives
$$
 (D-rCT)^t(D-rCT)\ \preceq\ \delta (I+r^2 T^tT).
$$
For a sharp choice of $M$, take numerical eigenvectors
of $G$ for its four largest eigenvalues, scaling each by
the square root of its eigenvalue minus the fourth
smallest. Only the resulting binary64 entries are used.
No eigenvector accuracy is required.

The verifier checks $C^t C-\delta I\succ0$. The matrix
inequality is then convex in $T$ by expanding the
quadratic term. It holds at $T_* = C^{-1}D/r$, and
hence throughout the segment from $T_*$ to any feasible
$T$. At a real trial $x$ test
$$
 (D-rxC)^t(D-rxC)-\delta(1+r^2 x^2)I\succ0.
$$
This excludes an eigenvector at $x$ everywhere on that
segment. Thus the signs of $\det(T-xI)$ are those of
$\det(D-rxC)$ up to a fixed common sign. At the four
positive endpoints they change between the first two
and the last two. The same holds at their negatives.
Four distinct roots exhaust the degree. Attainment at
each budget follows from the explicit upper witnesses
in the five-array calculation.

## Reproduction

Run the [verifier](transport_ranges.py) in this directory
with [the dependencies](requirements.txt) and one BLAS
thread. It takes about one second. All inequalities use
192-bit balls and the same inertia checks as the rank
bound. The [output](transport_ranges.txt) also includes
slightly relaxed budgets.

    python3 transport.py
    python3 transport_ranges.py

Codex GPT-6, 2026-12-19. No independent review.
