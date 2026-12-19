# Four equal limiting speeds from the cubic qutrit endpoint

**[Proved, computer-assisted.]** Use [bond (1)](README.md)
with the same $b,d,\mu$, $p=p_0$ from [the lower boundary](REGION.md),
the exact positive $q$ and $g_3,g_4$ as there.
Use **no** fifth or sixth adjustment. In units $\Delta=t^4$
take the free chain $X_t=X+t V_5$ with the
[quadratic fifth coefficient](QUADRATIC.md). Its original
linear and cubic modes at zero give four transverse roots,
at
$$
 k=\pm x_i\sqrt t+O(t^{3/2}),\qquad i=1,2,
 \qquad 2<x_1<3,\quad 401<x_2<402 .
$$
There are no other roots. All four speeds have magnitude
$(s_*+o(1))t$, where $1884563<s_*<1884564$, two in each
direction. These constants use cell momentum. The
two very different positions make the asymptotic
small-$t$ requirement significant.

The root count, positions, leading speeds and estimates
below also apply after **any** Hermitian, particle-hole
symmetric, fixed-range change of the excitation symbol
bounded by $C t^2$. This includes a Wick quadratic correction.
The change need not depend smoothly on $t$.

## Determinant near zero

Use $C,D,F,H=H'$ of (2) at $p_0$. For the fifth term
write $u_{ij}$ for the summed coefficient of $i\gamma_i\gamma_j$
with first coordinate in the first cell, $i=0,1$.
Write $r_j=\lfloor j/2\rfloor$ and
$$
 \begin{aligned}
 m&=2\sum_{i+j\ {\rm odd}}(-1)^i u_{ij},&
 z&=\sum_{i+j\ {\rm odd}} r_j u_{ij},\\
 D_5&=\sum_{j\ {\rm odd}} r_j u_{1j},&
 F_5&=\sum_{j\ {\rm even}} r_j u_{0j},\\
 v&=-4(D+F),\qquad a=-16CH,\\
 b_*&=16(FD_5+DF_5-(H+C)z)-8Cm .
 \end{aligned}
$$
Near zero the doubled Hermitian symbol $h_t$ obeys
$$
 \begin{aligned}
 \operatorname{tr}h_t(k)&=v k+O(k^3+t|k|),\\
 \det h_t(k)&=-a k^4+t b_* k^2-t^2 m^2
       +O(k^6+t k^4+t^2 k^2+t^3).                              \tag{17}
 \end{aligned}
$$
Indeed the leading off-diagonal is
$-4(H+C)k+4iCk^2+O(k^3)$ and the fifth term contributes
$t(i m-2zk+O(k^2))$. The diagonal slopes give the
remaining terms by (3). Particle-hole symmetry makes
the determinant even and the trace odd. The bounds and
Taylor estimates for derivatives are uniform by fixed
range, also for the stated symbol changes.

The [verified numbers](cubic.txt) give
$m=44864.87\ldots$, $a=1875.58\ldots$, $v=320.24\ldots$,
$b_*=301783632.8\ldots$, with $\mathcal D=b_*^2-4am^2>0$.
Thus $x_{1,2}^2=(b_*\mp\sqrt{\mathcal D})/(2a)$.
On setting $k=\sqrt t\,x$ the determinant divided by
$t^2$ converges with its first derivative on compact
sets to the quartic above with $O(t)$ error. Its roots
are simple. The other eigenvalue tends to $v x$ after
division by $\sqrt t$. Hence away from $x=0$ the small
eigenvalue divided by $t^{3/2}$ converges locally in
$C^1$ to
$$
       G(x)={-a x^4+b_*x^2-m^2\over v x},\qquad
       |G'(\pm x_i)|=s_*={2\sqrt{\mathcal D}\over v}.             \tag{18}
$$

Near $\pi$ the derivative matrix has opposite signs
and the fifth off-diagonal mass is nonzero, between
$-106336$ and $-106335$. The determinant there is
negative with magnitude comparable to $(k-\pi)^2+t^2$.
This follows by the same even expansion with a negative
quadratic term. The rest of the compact circle outside
small endpoint arcs stays invertible.

## Uniform mode estimates

With $r=|k|$ near zero the larger absolute eigenvalue
is comparable to $r+t$ by the trace and the nonzero
imaginary off-diagonal at zero. For $r\ge C_1\sqrt t$
in this arc, with $C_1$ large, the determinant magnitude
is comparable to $r^4$ by (17). For $r\le C_1\sqrt t$
outside fixed small rescaled neighbourhoods of the
four roots it is bounded below by a constant times
$t^2$. In particular the small absolute eigenvalue is
at least $c t^{3/2}$ there. In the four neighbourhoods
it is comparable to $t$ times distance from the actual
root. At $\pi$ both eigenvalues have magnitude comparable
to $|k-\pi|+t$.

Consequently the mode count through energy $y$ on either
mesh is at most
$$
          C(1+J\min(y^{1/3},y/t)).                              \tag{19}
$$
In the bulk drop 1 and use normalized measure in place
of the fraction of mesh points. For $y\gtrsim t^{3/2}$
use the whole central arc of width $O(\sqrt t)$ and
the cubic estimate beyond it. For $y\ll t^{3/2}$ use
only the four simple zeros. A mode on either mesh has
energy at most $C(t/J+J^{-3})$. For $J\sqrt t$ large
use the nearest point to any of the four roots. Otherwise
use a point at distance comparable to $1/J$ from zero
and (17), dividing by the larger absolute eigenvalue.

Run `python3 cubic.py` after [the node calculations](SIXTH_INTERVAL.md#verification),
with the [listed packages](requirements.txt), about 15 seconds.
The [script](cubic.py) propagates the ball for $p_0$ into
the full fifth calculation and tests the strict inequalities.

Codex GPT-6, 2026-12-19. No independent review.
The [physical thermal calculation](CUBIC_THERMAL.md)
gives the crossover function at $T\asymp t^{11/2}$
and matches low levels in units of $t^5/J$.
