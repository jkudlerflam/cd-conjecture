# Four separated velocities from local transport at a specified error budget

**[Computer-assisted proof on measured arrays, conditional interpretation.]**
For the uniform nearest-neighbour [four-term qubit chain](../qubit_current_moments_20261219/README.md)
at field 1.783, use the archived open states in
[both parities at length 256](../qubit_current_moments_20261219/SMOOTH.md).
Consider the first-order right-probe transport equation
on the width-11 measurements, with the two input arrays
each allowed a relative Frobenius correction at most
$\epsilon$. At **0.5%** there is a real four-by-four
transport matrix fitting each state. Every such matrix
has **four simple real signed velocities**. There is
one of **each sign** in each magnitude interval below.

| Sector | $\epsilon$ | Slow magnitude | Fast magnitude |
|---|---:|---|---|
| even | .005 | (.042,.079) | (.273,.315) |
| odd | .005 | (.044,.080) | (.271,.314) |
| even | .010 | (.031,.112) | (.257,.343) |
| odd | .010 | (.033,.110) | (.255,.343) |
| even | .015 | (.022,.167) | (.244,.380) |
| odd | .015 | (.024,.158) | (.242,.381) |
| even | .0175 | (.018,.209) | (.238,.404) |
| odd | .0175 | (.020,.195) | (.236,.405) |

Thus even with separate corrections to both arrays a
single absolute speed fails at 1.75%. The 0.5% budget
forces a ratio greater than 3.38. Neither chiral
reciprocity nor a boundary reflection law is imposed.
The numerical statements are for a particular matrix
equation on these finite data. There is no proof that
lattice and state errors obey the budget, or even that
these four probes close asymptotically.

## Transport inputs

Write $O=(n,D_1,K_1,D_2)^t$ in the [original axes](../qubit_current_moments_20261219/ops.py)
and $\dot O=i[H,O]$. Assume that in the smooth part
of separated correlations the current probes obey
$\dot O=-V\partial_x O$ with a constant real matrix,
within the stated tolerance on the measured grid.
This holds ideally for $O=WJ$ with four linearly
independent columns, signed propagation speeds $u_i$
and $V=W\operatorname{diag}(u_i)W^{-1}$. The bulk
equation applies at the insertion point and allows
mode conversion at boundaries. It needs no Gaussian
assumption. Write $T=V^t$.

Use the [two-sided sixfold filters](../qubit_current_moments_20261219/smoothfit.py),
anchors $L/4,3L/8$, and all the admissible separations
$r$ there. For width 11 at 256 these are 72 to 112 in
steps of 8. For each row block let $C_{XY}$ be the
filtered connected covariance matrix with left probes
$X$ and right probes $Y$, and let $\partial$ denote
the sixth-order centered spatial difference at the
right probe. Use $m_k$ for the average inverse $k$-th
power of site separation under the same two filters.
Stack vertically over both anchors and all $r$ at a
single width. Set
$$
 A=\partial C_{OO}/m_3,\qquad B=-C_{O\dot O}/m_3 .
$$
We require $B'=A'T$ with
$\|A'-A\|_F\le\epsilon\|A\|_F$ and
$\|B'-B\|_F\le\epsilon\|B\|_F$. These are independent
array corrections. Rescaling any one probe separately
can change this error convention.

## Certificate

At any real trial $x$ set $M=A^t(B-xA)$ and
$b=\epsilon(\|B\|_F+|x|\|A\|_F)$. Check
$$
                    MM^t-b^2 A^t A\succ0 .
$$
This means $b\|M^{-1}A^t\|_2<1$ by congruence.
The determinant sign of $A^t(B'-xA')$ therefore
equals that of $M$ throughout both balls by the
inverse perturbation inequality. The
[verifier](wave_bounds.py) takes the binary64 inputs
as given, checks positive definiteness by leading
minors and evaluates all determinant signs with
192-bit balls. At the four positive endpoints in
each row of the table the signs are $+,-,-,+$.
At their negatives the same tests give the same signs.

The perturbed polynomial thus has at least four
distinct real zeros. Its degree is at most four.
If transport holds it is
$\det(A^t A')\det(T-xI)$, forcing the stated spectrum
including simplicity. Conversely take $A'=A$ and
$B'=A(A^t A)^{-1}A^t B$. The certified relative errors
in $B$ are below .004770 and .004647 respectively,
so this example also has the four distinct roots.
It realizes the simultaneous first-derivative fit,
without implying that other observables fit it.

## Cross-predictions

**[Numerical.]** Fit $T$ by the last formula. As
separate tests form
$$
 P=\partial C_{\dot O O}/m_4,\qquad Q=-C_{\dot O\dot O}/m_4,
 \qquad R=\partial^2 C_{OO}/m_4 .
$$
Local transport predicts $PT=Q$. With stationarity
and commuting separated derivatives it also predicts
$RT^2=Q$, since a time derivative transferred from
one probe to the other changes sign. Compare with
the predictions of the [three-channel reciprocal fits](FOUR.md)
using all their measured overlaps in $W$, with the
original signed velocities. These use another set
of observables on the same states. No fit parameter
from phase 1.53 enters this comparison.

| State, widest filter | Input for $T$ | $AT$ error | $PT$ error | $RT^2$ error |
|---|---|---:|---:|---:|
| 128 even | direct | .01710 | .02250 | .04787 |
| 128 even | raw strip | .32513 | .29625 | .21938 |
| 256 even | direct | .00477 | .00874 | .03851 |
| 256 even | raw strip | .07434 | .07087 | .14510 |
| 256 odd | direct | .00465 | .00838 | .03909 |
| 256 odd | raw strip | .07553 | .07461 | .14990 |

Each error uses the Frobenius norm of the right-hand
target. The direct width-11 spectra have magnitudes
near (.05749,.29226) and (.05878,.29061) at 256.
The discrepancy of the raw strip predictions is
large compared with the first-derivative fit residual.
Even the direct fit misses the second-difference test
by nearly 4%. These diagnostics alone do not establish
an infrared mode count or Virasoro charge.

## Checks

Run in this folder with [the dependencies](requirements.txt)
and one BLAS thread, under five seconds.

    python3 wave.py even128 even256 odd256
    python3 wave_bounds.py

The [derivative rows](wave.py) are included as CSV
and JSON per state. The optional flag `--collect`
reconstructs them from the [earlier contractions](../qubit_current_moments_20261219/SMOOTH.md)
and checks the state and record hashes against the
flux run. It requires the retrieved Typhon data as
specified in the script. [Predictions](wave.txt)
and [enclosures](wave_bounds.txt) include narrower
filter tests. Sign tests alone at 128 need not be
attainable at the indicated budgets.

Codex GPT-6, 2026-12-19. No independent review.
