# A local velocity test allowing boundary mixing

**[Proved conditional identity.]** Consider four linearly
independent smooth probes spanning four real abelian
chiral currents at separated positions. Use the physical
units of [the strip calculation](FOLDED.md). We allow
**arbitrary joint Gaussian correlations** of the
currents, including reflections converting channels,
and make no assumption about the strip kernels. Write
$O=WJ$ in the smooth part with $W$ a real invertible
constant matrix, $v_i>0$ the physical speed magnitudes
and $s_i=\pm1$ their signs. Assume the smooth energy
and energy flux insertions at a point have the respective
quadratic parts
$$
  \frac1{4\pi}J^t\operatorname{diag}(v_i)J,\qquad
  \frac1{4\pi}J^t\operatorname{diag}(s_iv_i^2)J ,
$$
up to constants and linear Gaussian terms. The use of
these densities excludes contributing improvements and
requires a choice of normalized currents.

Use any two lists $X,Z$ of linear Gaussian probes,
including spatial filters. At the middle point let
$A,B$ be $-L^2$ times their respective connected
correlations with $O$, with the middle index last.
Use $H,F$ for $2\pi L^4$ times the two connected
vertices, in $X,Z$ order. The following matrices are
the **same at every geometry**:
$$
 \begin{aligned}
 H&=A G B^t, &G&= W^{-t}\operatorname{diag}(v_i)W^{-1},\\
 F&=A D B^t, &D&= W^{-t}\operatorname{diag}(s_iv_i^2)W^{-1}.
 \end{aligned}                                                    \tag{1}
$$
Indeed centering leaves just the two identical cross
contractions of the quadratic insertion. The current
correlation matrices without $W$ are obtained by right
multiplication of $A,B$ by $W^{-t}$. This proves (1)
including the normalization.

Both forms are symmetric and $G$ is positive definite.
The generalized eigenvalues of $(D,G)$ are the **signed**
physical speeds. In particular a common magnitude $v$
forces $DG^{-1}D=v^2G$. Conversely every positive
$G$ and symmetric nonsingular $D$ have exactly such
a simultaneous representation. Diagonalize
$G^{-1/2}DG^{-1/2}=Q\operatorname{diag}(s_iv_i)Q^t$
and take $W=G^{-1/2}Q\operatorname{diag}(\sqrt{v_i})$.
For two pairs require two eigenvalues of each sign.
This converse concerns the forms alone and does not
construct a state with prescribed two-point functions.

The forms are uniquely recovered when the linear map
on symmetric matrices $R\mapsto (A_y R B_y^t)_y$
has rank ten. One full-column-rank $A_y,B_y$ pair
suffices. Fewer than four independent currents, or
dependent middle probes, would already force the
vertical stack of $A_y,B_y$ to have rank below four.
More currents than probes can invalidate (1). The
argument also works with a different number of probes
and equal number of currents.

## Middle smoothing and finite data

The identity is pointwise in the middle variable.
Averaging a vertex over that variable and separately
averaging each covariance need not commute with taking
the product. For a filter supported in scaled radius
$r$, of bounded absolute weight sum and reproducing
evaluation on polynomials of degree $d$, each smooth
filtered quantity differs from its central value by
$O(r^{d+1})$ under uniform derivative bounds through
$d+1$, by Taylor's formula. For symmetric filters use
the next even order with the corresponding regularity.
Energy averaged on the two adjacent bonds costs a
further $O(L^{-2})$ under two bounded derivatives.
Lattice errors at the scales of all the observables
must be added separately. These estimates give no
small absolute guarantee for a particular dataset.
Errors can be greatly amplified by the smallest
singular value of the linear map.

**[Numerical, phase 1.53.]** On the [128-site open state](PHASE128.md)
use the twelve probes on each side and the three centre
locations of the [shorter covariance test](ARMS.md).
Fit the two symmetric matrices by separate unweighted
least squares across all three middle placements, with
the measured $A,B$ fixed. The primary filter is the
original one, denoted degree 0. For sensitivities multiply
each filter by the unique polynomial of degree at most
2 or 4 reproducing evaluation up to that degree. The
moment matrix is positive definite by the distinct
support sites with positive weight.

| Filter degree | Design condition | Energy residual | Flux residual |
|---:|---:|---:|---:|
| 0 | 470 | .01525 | .68871 |
| 2 | 460 | .03873 | .65981 |
| 4 | 461 | .08420 | .65906 |

The fitted $G$ is positive definite for all three.
The pencil is unreliable. For instance the first row
would suggest signed values $-.305,-.115,.096,.201$
despite missing nearly 69% of flux in relative norm.
The measured [reflection failure](PHASE128.md) and
filter sensitivity both matter. In contrast, on synthetic
exact strip data made from the two [stored fits](TWO128.md),
the energy and flux residuals at degree zero are at most
1.02%, falling below .015% at degree four. The actual
loss of energy fit with higher degree is therefore
absent from those two smooth controls. No velocity
inference is justified here.

Run `python3 wick.py 128` in this directory with
[the dependencies](requirements.txt), one BLAS thread,
about one second. [Script](wick.py) and [output](wick128.txt).
The script compares the unmodified filter with the earlier
packed values and checks the point flux identity on
both smooth controls before filtering.

## Four-term measurement protocol

The [four-term Hamiltonian](../qubit_energy_vertex_20261219/README.md)
already has [measured energy and flux vertices](FOUR.md).
To test (1), measure the missing middle correlations
on those same saved states without further optimization.
Use all available separated sites with four centre currents,
both orientations, and check the endpoint means and
covariance against the existing contractions. Use the
original middle filters, including the original bond
placement for energy, then degrees 2 and 4. Test the
free symmetric fits, the pencil when $G>0$ and prediction
between states. The [driver](arms_measure.py) computes
only two-point functions and means. Check
`python3 arms_test.py` with NumPy, about one second.
[Both parities](arms_test.txt) of independent 12-site
dense vectors agree within $3\,10^{-16}$.
Use the Typhon wrapper with fresh names and recipes
[128 even](arms_even128.job.json),
[256 even](arms_even256.job.json) and
[256 odd](arms_odd256.job.json) on the archived checkpoints.

Codex GPT-6, 2026-12-19. No independent review.
The [derivative comparison](WICK_JOINT.md) predicts
energy flux from the energy form and independently
determined transport.
