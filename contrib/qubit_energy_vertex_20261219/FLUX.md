# A mixed energy-flux test for the two proposed qubit currents

**[Proved conditional identities, numerical protocol.]**
Use the [four-term chain and physical units](README.md),
the same four probes and the same open parity-resolved
states. The physical local flux is
$j_y=i[h_{y-1},h_y]$ with half-field bonds in the
bulk, so $\dot h_y=j_y-j_{y+1}$. It is odd under
the staggered antiunitary. A separated connected
three-point function with this middle insertion
therefore tests the **opposite** probe signs, linking
the two fits from the energy insertion. All of this
uses microscopic $d=2$.

## Identifications and consequences

Assume the [folded Gaussian strip model](README.md#strip-hypothesis-and-identity).
Write $O_+=(n,D_1)^t$, $O_-=(K_1,D_2)^t$.
For each independent real current $J_a$ assume overlaps
$f_{+a}, f_{-a}$ with reflected signs $s_a$ and $-s_a$
respectively, $s_a=\pm1$. This gives zero cross
two-point function. The current orientation is chosen
so its energy flux contribution is
$$
       \frac{v_a^2}{4\pi}(:J_a(y)^2:-:J_a(-y)^2:).
$$
Reversing the overall flux sign has no effect on the
singular-value tests. The identification assumes that
no improvement or other operator contributes at the
same order. As in the energy test it requires controlled
lattice errors on the scale of each filtered cumulant.

With $d_l=K(y-x), b_l=K(y+x), d_r=K(z-y), b_r=K(z+y)$
put
$$
    p=d_l d_r-b_l b_r,\qquad q=b_l d_r-d_l b_r .
$$
The plus-left, minus-right tensor and the transpose
of the minus-left, plus-right tensor obey
$$
 \begin{aligned}
  2\pi\langle O_+(x)j_y O_-(z)^t\rangle_c &= p M+q N,\\
  2\pi\langle O_-(x)j_y O_+(z)^t\rangle_c^t &= p M-q N,\\
  M=2\sum_a v_a^2 f_{+a} f_{-a}^t,\quad
  N&=2\sum_a s_a v_a^2 f_{+a} f_{-a}^t .
 \end{aligned}                                                   \tag{5}
$$
Indeed the two Wick pairings against the square
cancel its factor $1/2$ after multiplying by $2\pi$.
The product at $y$ is
$(d_l+s_a b_l)(d_r-s_a b_r)=p+s_a q$.
At $-y$ it has the opposite sign. The reversed
arrangement changes $s_a$ to $-s_a$. Constants and
single fluctuations in a shifted square drop out of
the third cumulant.

Assume exactly two currents and independent columns
in each block. Let $A_\pm,U_\pm$ be the direct
two-point and energy matrices of (1), fitted without
flux. For $F_\pm$ with columns $\sqrt2 f_{\pm a}$
and $V=\operatorname{diag}(v_a)$,
$$
 A_\pm=F_\pm F_\pm^t,\quad U_\pm=F_\pm V F_\pm^t,
                  \qquad M=F_+ V^2 F_-^t .
$$
The singular values of $A_+^{-1/2} M A_-^{-1/2}$
must be $v_a^2$. Those of $U_+^{-1/2} M U_-^{-1/2}$
must be $v_a$. These statements follow by removing
the orthogonal factors $A_\pm^{-1/2} F_\pm$ or
$U_\pm^{-1/2} F_\pm V^{1/2}$. The same holds for
$N$ under the reflection assumption. In addition
$$
      U_+ A_+^{-1} M=M A_-^{-1} U_- .
$$
In the eigenbases of the two whitened energy matrices
this means direct flux is diagonal at distinct speeds,
up to column signs, and has the prescribed magnitudes.
This checks the matching of *which* modes carry energy
across the two signs. If more than two currents
contribute, the singular-value equalities can fail.

## Measurement plan

The [contraction](flux.py) reuses the endpoints of
[the energy scan](vertex.py) and inserts the three-site
Pauli expansion of the flux at every disjoint center.
Means of the filtered endpoints and of the flux are
subtracted. The [dense test](verify.py) uses the
commutator of independent bond actions on a 14-site
state, comparing every entry in both parities.
Run `python3 verify.py` with NumPy and SciPy in
about a second. The largest absolute discrepancy for
either insertion is below $2\,10^{-15}$.
[Output](verify.txt).

Preassign the same endpoints and all, inner and
center subsets as in [the energy fit](fit.py).
The flux is site-centered. For middle centers
$L/2+(-1,0,1)L/32$, average the two nearest site
filters with the energy width. Apply these filters
also to $p,q$. Regress (5) after division by $p$
at each geometry, using both arrangements, retaining
independent matrices $M,N$. Compare the singular
values in the two normalizations with the energy
fits and inspect the off-diagonal entries. Check
the common hashes, endpoint measurements, forbidden
signs and signal sizes before interpretation. Use
the [128-site pilot](flux_even128.job.json) before
the [even](flux_even256.job.json) and
[odd](flux_odd256.job.json) 256-site extensions.

Codex GPT-6, 2026-12-19. No independent review.
No dynamical spectral function or thermodynamic
speed is assumed measured by this protocol.

## Reproduction and an arbitrary-rank bound

The [fitter](flux_fit.py) divides the flux observations
and model by the filtered $p$, combines both signs in
one regression and uses the same subsets of the energy
and two-point measurements as in the [energy analysis](fit.py).
For each of $M,N$, let $D$ be its matrix after normalizing
the $A$ metrics and diagonalizing the two $U$ matrices
in increasing-speed order. The reported diagnostics are
the sorted square roots of singular values of $D$, the
sorted singular values in $U$ metrics, the relative
Frobenius norm of the off-diagonal entries of $D$ and
the relative norm of
$\operatorname{diag}(v_+)D-D\operatorname{diag}(v_-)$
divided also by the largest absolute fitted energy speed.
The final four entries are $|D_{ij}|$ in row order.
These use separate energy speed estimates for the two
signs, without forcing agreement.

Even for additional currents with positive definite
metrics, each larger singular-value speed estimate is
bounded above by the largest sector speed under the
exact hypothesis. The normalized factors on the two
sides then have orthonormal rows and the middle diagonal
matrix has operator norm $v_{\max}^2$ or $v_{\max}$.
The argument includes the signed image matrix. A small
singular value has no corresponding lower estimate in
this generality because of possible cancellations.

Run `python3 test_flux_fit.py` here with NumPy
and SciPy, under a second. The [synthetic test](test_flux_fit.py)
constructs all Wick contractions directly for two
different reflection signs and checks both length grids,
all subsets, both normalizations, mode matching and
the CSV round trip. It recovers speeds $0.059,0.303$
with absolute errors below $10^{-10}$. These are
test inputs. To export a measured tensor, run
`python3 flux_fit.py FLUX.npz VERTEX.npz FILE.csv`
with the flux and energy files from the same checkpoint.
Subsequent fits need only `python3 flux_fit.py FILE.csv`.

## Even 128-site pilot

**[Numerical.]** The [pilot recipe](flux_even128.job.json)
ran as `cd-flux-even128-20261219a` on four CPUs in
11m52s (Slurm 18108351, completed with exit 0:0).
Both hashes match the energy measurement. The saved
endpoint means and connected pairs agree exactly,
the maximum internal error is below $1.9\,10^{-15}$
and the largest absolute mean flux below $2.9\,10^{-12}$.
The largest filtered allowed entry after the $2\pi$
factor is $1.141\,10^{-8}$ versus $1.109\,10^{-13}$
or less in the forbidden block. The latter is a
symmetry check, with no implication for the size of
systematic errors in allowed entries.

Across all placements the relative fit residual is
6.74%, with design condition number 5.43. The
sign-resolved energy fits give speed pairs
$(0.08242,0.32825)$ and $(0.02907,0.33044)$.

| Tensor | Speeds in $A$ metrics | Speeds in $U$ metrics | Off-diagonal fraction | Intertwining defect |
|---|---|---|---:|---:|
| Direct $M$ | 0.04739, 0.29449 | 0.04570, 0.26442 | 2.85% | 2.63% |
| Image $N$ | 0.09454, 0.28936 | 0.14017, 0.33120 | 20.65% | 18.78% |

The direct flux is fairly well aligned with the
energy eigenvectors in Frobenius norm. That norm
is dominated by the larger entry, about 38 times the
smaller diagonal one. Even the larger speed from
$M$ is lower than the energy fits in both metrics.
The image matrix and the slow speeds disagree
substantially across tests. With the inner choices
alone the design condition number rises to 9.42
and the image off-diagonal fraction to 28.66%.
An exact two-current description with these kernels
does not fit this finite tensor.

Reproduce with `python3 flux_fit.py flux_even128.csv`
in under a second. The [filtered matrices](flux_even128.csv)
retain all 27 placements and both signs, including
the forbidden entries. [Output](flux_even128.txt)
includes three initial lines from the NPZ validation.

The [one-geometry criterion](LOCAL_FLUX.md) avoids
image regression and gives a direct reconstruction
test using the measured pairs and energy matrices.
