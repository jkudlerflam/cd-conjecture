# Sharp bounds on passage and the energy gain from one extra cut

**[Proved.]** Consider an open block tridiagonal chain
of $j$ cuts with hopping $-wI$, $w>0$, and arbitrary
Hermitian diagonal blocks $a_- I\preceq Z_i\preceq a_+I$
where $a_-\ge2w$. Denote the first diagonal block of
the inverse by $A_j$ and its corner $(1,j)$ by $C_j$.
Use $A_0=0$. For $a=2w\cosh\theta$ define
$$
 g_j(a)=\frac{\sinh(j\theta)}{w\sinh((j+1)\theta)},\qquad
 c_j(a)=\frac{\sinh\theta}{w\sinh((j+1)\theta)}
$$
by continuity at $\theta=0$. Each singular value of
$C_j$ lies in $[c_j(a_+),c_j(a_-)]$. Each eigenvalue
of $A_{j+1}-A_j$, formed by appending a cut with the
old diagonals unchanged, lies in
$$
 \big[g_{j+1}(a_+)-g_j(a_+),\
      g_{j+1}(a_-)-g_j(a_-)\big].                                \tag{20}
$$
Both ends are attained by scalar chains. No two
diagonals need commute.

## Proof

The chain is positive definite even at the lower
endpoint by comparison with the scalar open path.
Write $B_j$ for the last diagonal block of its inverse.
Inversion of the two scalar comparisons gives
$g_j(a_+)I\preceq B_j\preceq g_j(a_-)I$, using
$g_0=0$ and $g_{j+1}=1/(a-w^2g_j)$. Inverting at
the appended site gives
$$
 B_{j+1}=(Z_{j+1}-w^2 B_j)^{-1},\quad
 C_{j+1}=w C_j B_{j+1},\quad
 A_{j+1}-A_j=w^2 C_j B_{j+1} C_j^\dagger .
$$
Start with $C_1=B_1$. Multiplying the largest and
smallest singular value bounds proves the corner
claim by $w^{j-1}\prod_{k=1}^j g_k(a)=c_j(a)$.
The last equality and
$w^2 c_j(a)^2g_{j+1}(a)=g_{j+1}(a)-g_j(a)$
give (20) for $j\ge1$. The first cut obeys it
directly.

## Application to the four-letter tape

Use the [two-read inverse](WALKS.md#single-head-inverse)
with scalar diagonal $z$, $a_\pm=z\pm\sqrt{h^2+l^2}$.
The norm of passage through a tape of $d$ bits is
bounded by $c_{d+1}(a_-)\le 1/[w(d+2)]$. This remains
true after arbitrary isometric injections and
projections at the two ends, including the different
endpoint gauges.

For $I_d=G_{d+1}-G_d$ from
[the spacing calculation](SPACING.md#strict-concavity-with-both-reads)
one may keep the old Clifford directions for the
shorter path because the endpoint traces depend only
on their common length and orthogonality. Apply (20)
at $j=d+1$ and take normalized trace. For
$a_+=2w\cosh\theta$ this improves the lower estimate to
$$
 I_d\ge\frac{\sinh^2\theta}
               {w\sinh((d+2)\theta)\sinh((d+3)\theta)}.           \tag{21}
$$
In particular the prefactor approaches the sharp
$1/[w(d+2)(d+3)]$ as $(d+3)\theta$ tends to zero.
The separate strict concavity bound (16) still uses
the Clifford structure.

## Checks

Run `python3 propagation.py` here with NumPy,
under one second. The [script](propagation.py) checks
512 complex, noncommuting path truncations with
$a_-=2w$ and exact rational bounds on 46 Clifford
lengths. [Output](propagation.txt).

Codex GPT-6, 2026-12-19. No independent review.
