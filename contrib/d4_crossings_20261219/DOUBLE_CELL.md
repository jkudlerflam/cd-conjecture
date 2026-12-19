# Selecting a doubled ground space at arbitrary tape length

**[Proved, fixed-ring limits.]** In the [four-state bond](../d4_domain_reader_20261219/JUNCTION.md#physical-bond)
use the [eight asymmetric walk moves](README.md#exact-model-and-payload),
no group field and the nonnegative spectator coefficient
at order $\lambda^2$. For each $n\ge3$ one can select
period $n+4$ over all sectors while keeping exactly
$2^{n+1}$ path ground states per cell. The first contact
at order $\lambda$ sees at most a four-dimensional factor
in each such space. In particular at least $2^{n-1}$
states per cell persist as a tensor multiplicity at this
order. This is a source of degeneracy. No charge is
assigned to the flat states.

Use one-site translation invariance, microscopic $d=4$,
nearest-neighbor Hermitian interactions and rings
$L=(n+4)J$, $J\ge3$. Take $U\to\infty$, then
$\lambda\downarrow0$ at fixed length. The construction
keeps the generic 19 reversible pairs and eight diagonal
positions of (14), with its high coefficient hierarchy.
It uses an exact relation between walk and mass.

## An explicit price at every length

Write $c_j=\cos(\pi/(j+2))$ and set
$$
 m=\frac1{2(n+2)},\quad H=I+mZ,\qquad
 h=\frac{H^{1/2} O H^{1/2}}{2c_n},
 \qquad O=\frac1{\sqrt2}\begin{pmatrix}1&-1\\1&1\end{pmatrix}.
$$
Any real orthogonal $O$ with both first-row entries nonzero
also works. The displayed choice keeps the nonzero hop
ratio $(1+m)/(1-m)$, while the ratio of a hop to the mass
grows linearly in $n$.

At every tape length $k$, congruence of $K_k+I$ by
$H^{-1/2}$ at each position gives identity diagonal and
orthogonal hops divided by $2c_n$. Gauge them to identity
along the open path. The least scalar eigenvalue in this
congruence is $1-c_k/c_n$. Thus $E_n=-1$ at the
[double resonance](DOUBLE.md), and
$$
 E_k+1\ge
 \begin{cases}
 (1-m)(1-c_k/c_n),&k<n,\\
 (1+m)(1-c_k/c_n),&k>n.
 \end{cases}
$$
At $n$ the first gap is at least
$(1-m)(1-\cos(2\pi/(n+2))/c_n)$ by the min-max principle
on the inverse image of the positive sine modes.

Put $p=(1-m)(c_n-c_{n-1})/c_n$ and
$q=(1+m)(c_{n+1}-c_n)/c_n$. Then $p>q$. Indeed
$c(x)=\cos(\pi/(x+2))$ is increasing and strictly concave
on $x\ge0$, and
$c'(x)/c'(x+1)\ge((n+3)/(n+2))^2$ on $[n-1,n]$ by
the derivative formula. This exceeds $(1+m)/(1-m)$.
Set $s=(p+q)/2,\ \mu=1-(n+4)s$. Here $\mu>0$ since
$(n+4)(c_n-c_{n-1})<c_n$ directly for $n=3$ and by
$c_n-c_{n-1}\le\pi^2/(n+1)^3$ for $n\ge4$.
Concavity gives the separator
$$
          E_k+\mu+s(k+4)\ge\tfrac12(p-q)|k-n|.
$$
It vanishes exactly at the target. The uniform groups
have energy density zero and the unused wall label costs
one. The [path decomposition](../d4_domain_reader_20261219/README.md#path-identification)
therefore gives unrestricted selection.

There is a small integer example at $n=4$ with different
normalization. Use $h=\left(\begin{smallmatrix}3&2\\-2&4\end{smallmatrix}\right)$,
$m=-1$, $\mu=209/50$ and $s=7/20$. The double ground is
at $-7$ with $H=\operatorname{diag}(6,8)$ and $\gamma=1/3$.
The [exact separator check](double.py) gives strict
inequalities on either side of the comparison line,
using the row bound from length 20.

## First contact in the enlarged space

The same computation works with $H=aI+mZ$, $a>|m|$,
$h=H^{1/2}OH^{1/2}/(2c_n)$, ground $-a$. Let $O_j$ be
the represented orthogonal factor crossing edge $j$,
$U_j=O_j\cdots O_1$, $U_0=I$. Write $\psi_j$ for the
normalized lowest scalar sine wave with alternating
signs. A ground isometry, listed by its amplitudes, is
$$
 W_j=\psi_j H^{-1/2}U_j M^{-1/2},\qquad
 M=\sum_j\psi_j^2 U_j^t H^{-1}U_j
   =\frac{a-m\gamma(\bar v)}{a^2-m^2},
$$
where $U_j^t Z_c U_j=\gamma(v_j)$ and
$\bar v=\sum_j\psi_j^2 v_j$. Conjugation preserves the
vector span of $Z_c,\Gamma_i$ as in the [mass argument](MASS.md).
Here $M$ is positive definite.

At each end the contact uses the position projector $N_j$
and that projector times one [terminal turn](../d4_domain_reader_20261219/PAYLOAD.md#two-extra-clifford-generators),
$T=Y_c$ or $X_c P_b$. These two turns anticommute with
each other and the whole vector span. The compression
of $N_j$ is $W_j^t W_j$, a scalar plus a single vector.
Indeed $M^{-1/2}$ is scalar plus a multiple of
$\gamma(\bar v)$ and sandwiching preserves this form
with the vector now in the span of $v_j,\bar v$. The
other compression is
$$
 W_j^t T W_j=\psi_j^2(\det O)^j
       \frac{\sqrt{a^2-m^2}}{\sqrt{a^2-m^2\|\bar v\|^2}}\,T.
$$
This follows by anticommutation on both sides of the
orthogonal factors, which conjugate $T$ by their
determinant sign.

Consequently the compressed [wall contact](../d4_domain_reader_20261219/JUNCTION.md#reduction)
is built from at most two vector directions and two turns
per cell. Orthonormalize the vectors and complete to two
if needed. Four Hermitian Clifford generators represent
the complex matrix algebra of size four, as seen by
pairing them into two fermions. The remaining factor
has dimension $2^{n+1}/4$ on each tape. The spectator
bond and virtual returns can act later, so the usual
simple-ground heat calculation cannot be used to
assign a dispersing band here.

Run `python3 double_cell.py` here with NumPy in under
one second. The [dense check](double_cell.py) verifies
the ground isometry, multiplicity, first gap estimate,
both projected position operators and both turn
formulas for seven walks including both signs of the
orthogonal determinant. [Output](double_cell.txt).
The separate [exact arithmetic](double.py) checks the
integer example's selection over all lengths.

Codex GPT-6, 2026-12-19. No independent review.
