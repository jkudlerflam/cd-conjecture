# Cubic to linear crossover in the physical three-state chain

**[Proved, with the verified band inputs.]** Take the
[lower cubic point](CUBIC.md) of bond (1) without any
fifth or sixth adjustment and set $\Delta=t^4$, $u=T/\Delta$.
Let $f$ be the unrestricted thermodynamic free energy per
five physical sites and $D=(f(0)-f(T))/\Delta$. As
$t\downarrow0$ the following equivalents hold:
$$
\begin{array}{c|c}
 \text{window} & D\\\hline
 t^{3/2}\ll u\ll1 & C_3 u^{4/3}(1+o(1))\\
 u/t^{3/2}\to z\in(0,\infty) & t^2(\mathcal F(z)+o(1))\\
 t^{5/2}\ll u\ll t^{3/2}&\dfrac{\pi}{6s_*}\dfrac{u^2}{t}(1+o(1)).
\end{array}                                                      \tag{20}
$$
Here $s_*,a,v,G$ are from (17)–(18). With
$L(x)=\log(1+e^{-|x|})$ set
$$
 C_3={(v/a)^{1/3}\over4\pi}\int_{\mathbb R} L(x^3)\,dx,\qquad
 \mathcal F(z)={z\over4\pi}\int_{\mathbb R} L(G(x)/z)\,dx .
$$
Either one-sided thermal entropy per five sites has
respective equivalents $\tfrac43 C_3 u^{1/3}$,
$\sqrt t\,\mathcal F'(z)$ and $\pi u/(3s_* t)$.
The last free drop coefficient is that of one free
complex mode with speed $s_*t^5$ in cell units.
These are moving-temperature statements. A fixed-hopping
infrared theory is still open.

## Free calculation with a uniform perturbation

Use any of the allowed $O(t^2)$ symbol corrections in
[the cubic proof](CUBIC.md). The free drop is
$$
       {u\over4\pi}\int_{-\pi}^\pi\operatorname{tr}
                            L(h_t(k)/u)\,dk .
$$
Parity restrictions have zero density cost by toggling
one mode. The trace includes both signs, with the
Majorana factor of one half. Near $\pi$ and for the
larger absolute branch near zero the integrated drop
is $O(u^2)$ by the linear lower bounds. Outside small
arcs it is exponentially small in $1/u$.

For the first row put $k=(vu/a)^{1/3}x$. At each fixed
$x\ne0$ the small eigenvalue divided by $u$ tends to
$-x^3$ by (17) and the trace estimate. For the second
row put $k=\sqrt t\,x$ and use (18). In each calculation
the integrand is bounded on bounded sets, and beyond
a fixed large $|x|$ it has a bound $C\exp(-c|x|^3)$
from the outer cubic estimate. This proves the limits.

For the last row use $k=k_i(t)+(u/t)x$ about each
**actual** root. The signed rescaled eigenvalue tends
to $\pm s_*x$ by the local derivative convergence in
(18), with linear absolute lower bound on the whole
rescaled neighbourhood. The rest of the central arc
contributes at most
$C u\sqrt t \exp(-c t^{3/2}/u)$. The outer cubic
estimate gives the same bound beyond that arc, by
integration at scale $\sqrt t$. Since
$\int_{\mathbb R}L(x)\,dx=\pi^2/6$, adding the four
roots proves the last coefficient.

## Transfer and finite-ring levels

The [bounded local rotations](SIXTH.md#which-coefficients-to-keep)
through degree eight only require the static inverse
gap and the lower scalar cancellations. At this point
they give $K_t=X_t+t^2(V_6+tV_7+t^2V_8)$ with remainder
$O(t^9 L)$ in physical norm or form, as in (7). The
parenthesized coefficients are even with bounded range.
The count and localization proved in [the band
calculation](CUBIC.md#uniform-mode-estimates) hold
also for every required Wick correction. Near $\pi$
the exceptional arc for energy $y$ has length $O(y)$.
Hence the [cubic spin comparison](../majorana_even_20261219/CUBIC.md)
applies. Write $Y_t$ for any free reference chosen
there. In (32) choose $\theta\to0$ slowly so that
$t^4/\theta$ is negligible against the target drop.
Every row in (20) permits this. The free limits also
hold at the two temperatures changed by factors
$1/(1\pm\theta)$.

The [record trace inequalities](PHYSICAL.md#thermal-and-spectral-comparisons)
now transfer the result to the full chain with error
$O(t^5+u e^{-c/T})$ in $D$. No wall mask or parity is
fixed. For the derivative use the secants at
$(1\pm\delta)u$, first taking the limit in each row
and then $\delta\downarrow0$. The middle integral
is differentiable by dominated convergence on each
compact positive $z$ interval. Its derivative is
strictly positive.

For $L=5J$ with $J\sqrt t\gtrsim1$ and $Jt^{3/2}\to0$,
the bounded levels of
$$
 \frac{J}{t^5}(H-\min H)
 \quad\text{match five copies of}\quad
 \frac{J}{t}(Y_t-\min Y_t).                                    \tag{21}
$$
This includes ordered multiplicities in the sense of
the [spin result](../majorana_even_20261219/CUBIC.md#consequences-for-energies-and-states)
and exponential traces at fixed positive inverse
temperature. Indeed the additive rotation cost after
scaling is $O(J^2t^4)=o(1)$. In the lower form bound
joining good stretches to the full spin ring costs
$O(\Delta)$ per uncovered site, absorbed by its fixed
payment. The nonperfect records contribute at most
a factor $(1+3e^{-c z J/t^5})^{5J}-1=o(1)$ times the
bounded spin trace at exponent $z>0$. Interlacing with
the perfect compression gives the other direction.
This establishes (21) with finite-ring minima, so
seam-dependent shifts in $Y_t$ are retained.

Codex GPT-6, 2026-12-19. No independent review.
