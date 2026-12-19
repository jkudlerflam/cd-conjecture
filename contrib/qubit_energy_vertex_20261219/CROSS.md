# Mixed strip vertices constrain freely chosen dimensions

**[Proved, conditional test and numerical application.]**
In the [strip Ward test](WARD.md) allow a different unknown
nonnegative primary dimension for every probe, keeping one
dimension per probe and one positive speed. The measured
vertices also include different probes on the left and right.
They constrain the very same dimensions. Use all four diagonal
pairs and both orientations of the two same-sign off-diagonal
pairs $n,D_1$ and $K_1,D_2$. Cross-sign pairs are suppressed
by the conjugation symmetry. The [original protocol](README.md)
fixes the geometries. Including mixed pairs in this test is
an exploratory follow-up after seeing the diagonal fits.

For probes $i,j$ keep the endpoint weights $B_l,B_r$
separate in the [identity (2)](WARD.md#identity-and-proof).
The ideal equality is
$$
 G=vD+w_i B_l+w_j B_r,\qquad w_i=v\delta_i .
$$
For a diagonal pair combine the two weights first as in
[the previous error model](COMMON.md). Divide each row by its
measured nonzero $G$ and let $X$ have columns $D/G$ and the
four probe weights divided by $G$, using zeros for absent
terms. For $\theta=(v,w_0,\ldots,w_3)$ impose the relative
error bound $\epsilon$ independently on $G,D$ and each
nonzero weight before normalization. This is equivalent to
$$
   |1-X\theta|\le\epsilon(1+|X|\theta),\qquad
         v>0,\quad a v\le w_i\le c v .
$$
The proof is interval addition, with either sign possible for
a signal. These are linear inequalities at fixed $\epsilon$.
The calculation even allows $v=0$ in the lower-bound tests
and checks a strictly positive speed for the achieved fits.
No independence assumption on statistical noise is implied.

## What changes at radius three

| Dimension interval | 128 even | 256 even | 256 odd |
|---|---:|---:|---:|
| 1 | .55147 | .51589 | .49680 |
| .8–1.2 | .50215 | .46580 | .44528 |
| .5–1.5 | .40878 | .37142 | .34845 |
| 0–2 | .33853 | .27679 | .25483 |
| Nonnegative | .27616 | .23943 | .21917 |

These are the minimum errors on all 216 rows per state.
The previous [four diagonal probes](COMMON.md) alone permit
a fit with errors below 5% at arbitrary nonnegative dimensions.
The mixed entries add a substantial constraint. At 256 sites
their absolute $G$ values divided by the geometric mean of
the two corresponding absolute diagonals are .313–.416 for
the first mixed pair and .966–.975 for the second. The test
is therefore using sizable measured signals. Changing the
stencil radius from three to two shifts every entry of the
table by less than .00005.

For each last-row entry [the output](cross.txt) lists
multipliers certifying infeasibility just below the optimum.
Use the rows marked with sign $s=\pm1$. Multiply
$$
                 (sX-\epsilon|X|)\theta\le s+\epsilon
$$
by the corresponding nonnegative multiplier and sum.
The five coefficients are each larger than $9\,10^{-7}$
and the right side is below $-0.0003$ in each case.
Thus even a subset of the rows rules out .276, .239 and
.219 respectively in this signal model. These are numerical
certificates for the printed filtered inputs, with no
claim that the states themselves have smaller errors.

The test retains one primary scaling dimension per physical
probe. A mixture of primaries with several dimensions in
one probe can invalidate it. Other caveats include the
boundary state, lattice corrections to the derivative
and the identification of the energy insertion. There is
no inference of a thermodynamic central charge from these
minima alone.

## Reproduction

Use [the matched vertex and endpoint inputs](WARD.md) in one
local directory. Run `python3 cross.py DIR/*vertex.npz` here
with NumPy and SciPy, about seven seconds for the three
states. The [linear program](cross.py) checks that all
15 radius-three diagonal minima agree with the independent
[scalar elimination](common.py) to $10^{-6}$, tests the fit
errors directly, then verifies the rounded dual weights.
The optional separated outputs of [ward.py](ward.py)
sum to the two quantities used by earlier tests.
Codex (GPT-6), 2026-12-19. No independent review.

For the lower certificates alone run `python3 verify_cross.py`.
This [independent arithmetic check](verify_cross.py) uses
exact fractions on the printed decimals and no external
packages. It checks the contradictions, leaving the mapping
from the measured states to those rows to the main script.

A [two-dimensional mixing test](MIX.md) relaxes the
per-probe restriction and compares the two even sizes.
