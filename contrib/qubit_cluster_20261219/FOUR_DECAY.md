# Algebraic localization in quartet energy

**[Proved.]** For the [critical four-particle fibre](FOUR_TRACE.md)
and any exponentially summable source $F$, write $v=G_0^{-1}F$
in the completed energy space. There is $\delta>0$ such
that for each $R\ge2$ there is a test $h_R$ supported on
$\max(i,j,k)\le 2R+2$ with
$$
     \|h_R\|_\infty\le C_F,\qquad
     \|v-h_R\|_0\le C_F R^{-\delta}.                           \tag{32}
$$
Only the rate in the energy norm is asserted. The same
proof works at fixed $a>0$ on adding the positive raw
gradient terms and their boundary costs. The point is
to obtain very small errors from supports polynomial
in a logarithmic scale.

## A two-sided form comparison

Shift the three spacings down by two, using coordinates
in the nonnegative octant and sup radius $s$. Use $W$
of (13), $g=v/W$. There is $0<\xi<1$ for which the form
is comparable above and below to
$$
    \mathcal E(g)=\sum|\nabla g|^2+
        \sum_{i,j,k\ge2}(\xi^{i+j}+\xi^{j+k})|g(i,j,k)|^2.
$$
The upper bound and the gradient lower bound are (13).
For the remaining lower bound use the fixed-span
triangles of [the quartet enclosure](QUARTET_BOUND.md).
Reflect the subtriangle $i+j\le T$ to a square as in
its convergence proof. The squared mass there is
at most $C T^2\log(e_{\rm nat}T)$ times its full
triangle's two middle energies. Sum over spans, then
with exponential weights, and reflect right to left.
All constants are independent of support. At $a>0$
include $a\mathcal D_4(Wg)$ on both sides.

## Summable energy of the tails

Use dyadic shells $S_j=\{2^j\le s<2^{j+1}\}$, $j\ge0$.
Let $D_j$ be their contributions to $\mathcal E$, assigning
edges to the smaller radius. Include any additional
raw terms with the same convention. Their sum is finite
by completion. Put $E_j=\sum_{l\ge j}D_l$. We first have
$$
       A_j=2^{-2j}\sum_{S_j}|g|^2
            \le C\sum_{l\ge j}2^{-(l-j)/2} D_l .               \tag{33}
$$
The Poincaré inequality on $S_j\cup S_{j+1}$ of
[the shell argument](FOUR_TRACE.md#no-boundary-value-at-infinity)
bounds the difference of means by
$C2^{-j/2}\sqrt{D_j+D_{j+1}}$. For compactly supported
tests sum these differences to infinity, use
Cauchy-Schwarz with geometric weights, and include
the variance inside $S_j$. The result passes to the
completion by continuity of both sides. In particular
no limiting mean at infinity needs to be assumed.

Let $\eta$ vanish up to radius $2^j$ and equal one
beyond $2^{j+1}$, with Lipschitz constant $2^{-j}$.
For each fixed $j$ multiplication by $\eta$ preserves
the energy completion because its difference from the
identity has finite support and evaluations are continuous.
Use $\eta^2 v$ as test in the defining equation. The
finite-range product identity gives
$$
 \|\eta v\|_0^2
 \le |\langle F,\eta^2 v\rangle|+
    C\sum_{x,y:\,|x-y|_\infty\le2}
                 |\eta_x-\eta_y|^2(|v_x|^2+|v_y|^2).
$$
Indeed the difference from the real bilinear form
with $\eta^2 v$ uses the entries of $G_0$ multiplied
by $-(\eta_x-\eta_y)^2/2$. They are bounded even
though they have both signs. Apply the two-sided
comparison to $\eta v$ and use (10) on the first term.
For all $j\ge2$ we get
$$
 E_{j+1}\le C(A_{j-1}+A_j+A_{j+1})+C_F e^{-c2^j}.
$$
Thus by (33) and geometric summation
$$
         \sum_{l\ge n+2} E_l\le C E_n+C_F e^{-c'2^n}
                      \qquad (n\ge1).
$$
This first shows $T_n=\sum_{l\ge n} E_l<\infty$.
Since $E_n\le T_n-T_{n+2}$, one has
$T_{n+2}\le [C/(1+C)]T_n+C_F e^{-c'2^n}$.
Iteration gives $T_n=O_F(2^{-\alpha n})$ for some
$\alpha>0$. The same product estimate bounds
$\|\eta v\|_0^2$ by this order (with fixed index
shifts). Take $h_R=(1-\eta)v$ on the largest dyadic
scale no greater than $R$. This proves (32).

In particular the finite Dirichlet solve, the energy
projection onto its support, has at most the same
error. The exponent here need not be numerically good.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
