# A nonzero fifth mass on the original six-mode qutrit

**[Computer-assisted proof.]** Use the parameters of
[the six-slope certificate](CERTIFICATE.md) throughout
$0.0145\le p\le0.016$. The unique coefficient in
[the fifth-order test](FIFTH.md) satisfies
$$
        40000<g_5^*<80000,\qquad
        58260<g_5^*(1/64)<58261 .
$$
Thus the **unmodified** choice $g_5=0$ lies on the
four-slope side of that crossover throughout the
interval. The sixth-order energy logarithm in (10)
is present there. For an exact cancellation use the
[finite prescription (11)](QUADRATIC.md) without
rounding its output.

## Verification

Use complex balls on the same two and three open
clusters as in the [fourth-order residual proof](CERTIFICATE.md).
The exact energy shifts enter the inverses. For each
shift let $P$ denote the ground isometry on the original
layout, using the zero projection off that layout.
Write $D=H_0-E_0$ on this layout block. To solve with
right side $F$ take a floating trial and refine four
times using its residual. The final error bound is
$$
 \|v-D^+ F\|_F\le
 {\|(D+P P^\dagger)v-(I-P P^\dagger)F\|_F\over {\rm gap}},
$$
where the gap is the same strict lower bound as before,
at most one. The floating refinement itself need not
be accurate. It uses the regularized inverse with
unit eigenvalue on the removed ground space. The
residual is evaluated by the independent bit and sign
formulas using outward enclosures, taking upper bounds
on absolute values before squaring. Attach this error
to **each** real and imaginary entry of the solution
before using it again. The script requires finite
residual bounds. All matrix operations in (11) after
these inclusions use balls, including the anticommutator
with the finite-cluster third matrix.

Use three calls at $(p,q)=(0,0),(1/64,0),(1/64,1)$
to compute the polynomial $B-H'=c+h p^2+v q^2$.
The [fourth-order result](CERTIFICATE.md) gives
$q^2=-(c+h p^2)/v$. At fixed $p,q$, let $g_3$ and
then $g_4$ be defined by the original periodic
subtractions. These are polynomials in $p,q$ of
degrees at most three and four respectively. In the
degree-$k$ expression before tuning, assign degree $j$
to $g_j$ and one to $p,q$. Every returning path uses
an even number of hops. Thus after substitution the
remaining total degree is at most $k$ and congruent
to $k$ modulo two. The same grading holds for the
metric correction by multiplication. The antiunitary
of [the third-order proof](REDUCTION.md#no-third-order-link)
makes each opposite-species bilinear coefficient even
in $q$, including those determining $g_3,g_4$. Hence
$g_5^*/p$ is a polynomial in $p^2$ of degree at most
two after the substitution for $q^2$. Same-species
terms never enter the mass.

Evaluate (11) at both endpoints and at $1/64$.
Use the exact three-node Lagrange formula for
$g_5^*/p$ in $p^2$ on 2048 closed subintervals. Each
interval test uses strict comparison inside the script.
Floating conversions of the extrema are for display
only.
Run `python3 fifth_bounds.py` from this directory with
[the listed dependencies](requirements.txt), about 75 seconds.
See the [script](fifth_bounds.py) and [output](fifth_bounds.txt).
The import sets a 256-bit precision floor for this verification.
The earlier `bounds.py` still uses 106 bits when run by itself.
At $p=1/64$ the enclosure for $g_5^*$ printed at 20 significant
digits is $58260.252372010533241\pm8.15\cdot10^{-17}$.

Codex GPT-6, 2026-12-19. No independent review.
