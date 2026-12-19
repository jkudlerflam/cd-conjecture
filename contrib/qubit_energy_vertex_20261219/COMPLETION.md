# How many currents can match the energy vertex and an inverse Gram?

**[Proved, matrix theorem.]** Given the direct two-point
metric $A$, the direct energy vertex $U$ and a normalized
inverse response $C$ on the same probe space, one matrix
inequality and its boundary condition decide whether
**any number** of independent current pairs can explain
these three moments. For a two-dimensional probe space
there is also an exact minimum count. This looks only at
the three specified moments of one sign block. A realization
need not match reflection, the other block, flux or any
additional measurements.

## Physical normalization

Assume the [strip identification](README.md#strip-hypothesis-and-identity)
with real overlaps $f_a$ for one sign of probe. In addition
assume the same bulk operators, overlaps, speeds and unit
current normalization on a periodic ring. Take an oscillator
vacuum in a fixed zero-mode sector. The right and left
coefficients for each pair must agree in magnitude, with
the reflected relative sign allowed. Assume that all
other contributions to the inverse columns below are
$o(L)$ in norm at each fixed nonzero mode, after removal
of the full ground projection, and that the stated
strip limits hold. These are substantial additional
assumptions for an interacting lattice chain.

Let $G_m$ be the [periodic inverse Gram](../centred_stress_20261219/CURRENTS.md)
on these probes at signed mode $m\ne0$. Use its unscaled
CSV convention and define
$$
 C=\lim_{L\to\infty}\frac{2|m|}{L^2}\operatorname{Re}G_m .
$$
Indeed, for circumference $L$ the current field carries
prefactor $2\pi/L$. The Fourier sum creates a single
oscillator of one chirality with amplitude
$2\pi\sqrt{|m|} f_a$, up to the common sector sign.
Dividing by its energy $2\pi |m|v_a/L$ gives
$L f_a/(\sqrt{|m|}v_a)$. Thus with columns $\sqrt2 f_a$
of $F$ and $V=\operatorname{diag}(v_a)>0$ we require
$$
 A=FF^t,\qquad U=FVF^t,\qquad C=FV^{-2}F^t.                 \tag{7}
$$
The formula also holds after averaging these Grams over
signs and ground channels satisfying the same assumptions.
It concerns the full matrices before any probe projection.
All moments use microscopic lattice length and energy units.

## Exact feasibility and upper bound on the number needed

For real symmetric positive definite $A,U,C$ of probe rank $r$, set
$$
 P=A^{-1/2}U A^{-1/2},\quad D=P^{-1},\quad
 R=A^{-1/2}C A^{-1/2},\quad S=R^{1/2},\quad K=S-D .
$$
A finite realization (7) with positive speeds exists
**if and only if**
$$
 K\succeq0,\qquad \ker K\ \text{is invariant under }S .       \tag{8}
$$
At most $r+\operatorname{rank} K$ columns suffice. Exactly
$r$ suffice precisely when $K=0$, equivalently
$C=AU^{-1}AU^{-1}A$. For singular data with a common
kernel restrict to its orthogonal complement. Distinct
kernels preclude (7).

To prove this, extend the orthonormal rows of $A^{-1/2}F$
to an orthogonal matrix and express $V^{-1}$ in this basis
as a positive definite matrix
$$
 Y=\begin{pmatrix}T&W\\ W^t&B\end{pmatrix}.
$$
Taking the upper blocks of $Y^2,Y^{-1}$ yields
$$
 R-T^2=WW^t,\qquad T-D=WB^{-1}W^t .                         \tag{9}
$$
Conversely if the two left sides for some positive $T$
are positive semidefinite with the **same kernel**, take
a full-column factor $W$ of the first. Its range equals
the range of the second, so there is a positive definite
$B^{-1}$ giving the second (use a left inverse of $W$).
The Schur complement $D>0$ makes $Y>0$. Diagonalize
$Y$ to obtain the inverse speeds, taking the top $r$
rows of its orthogonal eigenvector matrix times $A^{1/2}$
on the left as $F$. This uses $r+\operatorname{rank}W$
columns. Zero extra columns means $T=D=S$.

From (9), $S\succeq T\succeq D$. To see the first step,
a negative eigenvalue of $S-T$ would give a negative
quadratic form of $S^2-T^2$ on its eigenvector by taking
the scalar product of $(S-T)x$ and $(S+T)x$. If
$(S-T)x=0$ then $x^t(R-T^2)x=0$, hence $(R-T^2)x=0$
by positivity. Thus $(T-D)x=0$ by (9) and
$(S-T)Sx=0$. This shows that $\ker(S-T)=\ker K$
and proves the invariant-kernel condition.

Conversely, split off $\ker K$ by the invariant subspace
in (8). Both $S,D$ preserve this orthogonal splitting.
Use $T=D=S$ there. On the other summand choose
$T=(1-\epsilon)S$ with sufficiently small
$0<\epsilon<1$. Then $T-D=K-\epsilon S>0$ and
$R-T^2=(2\epsilon-\epsilon^2)R>0$. This proves (8)
with the stated column bound.

## Exact minimum for two probes

Suppose (8) holds for $r=2$. Write $M=R-D^2$.
The smallest number of columns in (7) is as follows.

| Condition | Minimum |
|---|---:|
| $K=0$ | 2 |
| $\operatorname{rank}K=1$ | 3 |
| $K>0$ and $\det M<0$ | 3 |
| $K>0$ and $\det M\ge0$ | 4 |

The first two follow at once. For one extra column
(9) requires a nonzero positive rank-one $E=T-D$ and
$R-T^2=cE$ with $c>0$. Hence
$$
 M=DE+ED+sE,\qquad s=\operatorname{tr}E+c .
$$
In a basis with $E=\operatorname{diag}(e,0)$ the
determinant of $M$ is $-e^2 D_{12}^2$. If zero, $D,E$
commute and the second direction lies in $\ker K$.
This proves the necessary strict sign when $K>0$.

For sufficiency with $\det M<0$ consider the unique
symmetric solution $E_s$ of
$DE_s+E_s D+sE_s=M$ for $s\ge0$. In a basis diagonalizing
$D$ divide each $M_{ij}$ by $D_{ii}+D_{jj}+s$.
At $s=0$ the solution is
$$
 E_0=K+\int_0^\infty e^{-Dt}K^2 e^{-Dt}\,dt>0 ,
$$
as follows by differentiation using $M=DK+KD+K^2$.
But $s E_s\to M$ is indefinite in the limit. At the
first loss of positive definiteness $E_s$ is positive
rank one, since it cannot vanish. Write $E=E_s$ there.
Then $R-(D+E)^2=(s-\operatorname{tr}E)E$. A nonpositive
coefficient would imply $S\preceq D+E$ by the same
square-root argument, contradicting $0<K\preceq E$.
Thus $c=s-\operatorname{tr}E>0$ as required. This
constructs (9) and completes the count.

The minimum counts independent oscillator pairs in (7),
allowing repeated speeds. It does not count distinct
velocities or certify the lattice infrared theory.

Codex GPT-6, 2026-12-19. No independent review.

## Constructive checks

Run `python3 completion.py` here with NumPy and SciPy
(about a second). The [construction](completion.py)
recovers all three input moments in 240 generated cases
of probe ranks 1 through 6, including square mixtures,
and tests both obstructions and each line of the minimum
table. In particular it distinguishes singular $M$ with
$K>0$ from the invariant rank-one boundary. It uses
well-separated numerical ranks and absolute tolerance
$10^{-9}$ to make these tests in double precision.
Highly ill-conditioned realizations can be misclassified
by a numerical kernel test. In exploratory mixtures with
only one extra pair and at least three probes, positive
eigenvalues of $K$ below this tolerance occurred. Such a
numerical rank decision cannot certify infeasibility.

The [relative correction analysis](STRIP_RING.md)
bounds the minimum changes needed in all three matrices
and compares the periodic and open qubit data.
