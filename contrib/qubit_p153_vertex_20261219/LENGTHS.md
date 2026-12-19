# A single current basis at both lengths and in both 256-site sectors

**[Computer-assisted proof on finite data.]** Use all
three four-term qubit states, even 128, even 256 and
odd 256. Require a single positive energy form $G$,
symmetric flux form $D$ and transport $DG^{-1}$ in
the [seven-array equations](SEVEN.md), with the
original physical probe axes and the stated filters.
The infimum of the maximum of all **21** relative
errors is bracketed by
$$
                    .04388233 < \epsilon_* < .04388234 .
$$
A witness has one speed of each sign in each of the
magnitude intervals $(.064,.065)$ and $(.313,.314)$.
The lower bound assumes no block pattern, sign or
simplicity of the trial spectra.

| States sharing the two forms | Optimal correction, rounded |
|---|---:|
| [128 even](SEVEN_LOWER.md) | 3.2891% |
| [256 even](SEVEN.md) | 2.9039% |
| [256 odd](SEVEN.md) | 2.8281% |
| [Both 256](PARITIES.md) | 2.9474% |
| All three | 4.3882% |

Enforcing the common forms across lengths has a much
larger effect than sharing across 256-site parities.
The measured middle covariances remain fixed, and the
free derivative inputs can be corrected separately
in each state. The statements are about simultaneous
fits to finite data. They do not identify a limiting
velocity, a physical systematic error or a central charge.

## Two directions suffice for a global exclusion

Sum three [quadratic lower bounds](SEVEN_LOWER.md),
one per state, in the same twenty independent symmetric
entries $\theta$. Use two real coordinates
$(s,t)^t=E(\theta-\theta_0)$ from the [proposals](lengths.json).
First bound both coordinates by .020 in absolute value.
Indeed, sum just the six vertex errors squared with their
positive weights and subtract the squared lower threshold
times that subset's weight sum. This must be nonpositive.
Write the result as $\theta^t A\theta-2b^t\theta+d$.
The verified $A\succ0$ gives for either row $u^t$ of $E$
$$
 |u^t(\theta-\theta_0)|\le
 |u^t(A^{-1}b-\theta_0)|+
 \sqrt{(b^tA^{-1}b-d)u^t A^{-1}u}
$$
by completing the square. The two bounds are below
.01819 and .01743 respectively.

In units of $10^{-6}$, the verified ranges cover the
square by the following successive tests.

1. Exclude $170\le |s|\le20000$ using three intervals
   on each side split at 700 and 4000, with $t$ free.
2. In $|s|\le170$ exclude $120\le|t|\le20000$.
3. In $|t|\le120$ exclude $22\le|s|\le170$.
4. In $|s|\le22$ exclude $18\le|t|\le120$.
5. In $|t|\le18$ exclude $9\le|s|\le22$.
6. Exclude the remaining central rectangle.

Each test uses its own multipliers. Build them from
the block formula in the [two-parity calculation](PARITIES.md),
using one or two supplied rows in the auxiliary sum
and multiplying the result directly by the stored scale.
There is no mixing with the previous multipliers.
These rows only generate trial matrices. Their search
used numerical weighted projections at selected values
of the two coordinates. The bound holds for every choice.

For the first tests minimize the resulting quadratic
at fixed $s$ as before. For the rest put
$\theta=\theta_0+Kx+Q^t z$ where $x=(s,t)^t$, $EK=I$
and the columns of $Q^t$ span the kernel of $E$. A
nonsingular two-column minor gives both by elimination.
For the quadratic $\theta^t M\theta-2h^t\theta+d'$
verify $Q M Q^t\succ0$ on all 18 remaining coordinates.
Eliminating them gives quadratic part
$$
 K^t\left(M-M Q^t(QM Q^t)^{-1}Q M\right)K .
$$
Both diagonal entries are strictly negative. Separate
concavity puts the minimum on the corners by minimizing
one coordinate and then the other. All corner values
are strictly positive. This excludes the lower threshold
with slack, irrespective of positivity of $G$.

## Witness and checks

Check the upper witness as in [the 256-site case](PARITIES.md)
with its own forms and positive projection weights.
Run the [verifier](lengths.py) in this folder with
[these requirements](requirements.txt) and one BLAS
thread, a few seconds. All inequalities use 192-bit
Arb arithmetic.

    python3 lengths.py

The [output](lengths.txt) gives the 21 errors, coordinate
bounds and least margins. Codex GPT-6, 2026-12-19.
No independent review.
