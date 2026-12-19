# Polynomial tolerances for the four-state selector

## Statement

**[Proved]** Keep the [same four-state Hamiltonian](README.md),
changing just $-3N_{WC}$ to $-v N_{WC}$. Take $m=n+1$ large,
$v=1+3/m$. There is an interval of wall prices $\mu$ of width
$\Theta(m^{-3})$, centered at $\Theta(m^{-2})$, giving exactly
one carrier and $n$ arbitrary ordered bits per cell. Throughout
the interval, every incorrect gap of length $l$ costs at least
$c m^{-4}|l-m|$ above the supporting density. The full spectral
gap outside the code is at least $c m^{-4}$, independent of
the ring length. The price can be varied by $c m^{-3}$ and
the contact strength independently by $c m^{-2}$ around the
central choice, decreasing $c$ if needed.

In this version the smallest literal coefficient is of order
$m^{-2}$. This trades the constant ratio in the first version
for polynomial tuning windows and a polynomial defect gap.
No change of operator basis is involved.

## All competing particle numbers and lengths

Retain $-F_l$ for the minimum excluding the wall price, now
allowing the carrier vacuum to win. Set $F_0=0$. The
[orbital argument](README.md) shows at most one negative
one-particle energy for every length. A bound orbital with
energy $2-2\cosh z<0$ and components proportional to
$\sinh((l+1-j)z)$ exists precisely when
$$
 v=\frac{\sinh((l+1)z)}{\sinh(l z)},\qquad
 l=L_v(z)=\frac{\log((v-e^{-z})/(v-e^z))}{2z},\quad
                      0<z<\log v .
$$
Indeed the right endpoint is Dirichlet, and the ghost value
on the left is $v$ times the first value. Equivalently
$$
 L_v(z)=\sum_{k\ge1}v^{-k}\frac{\sinh(kz)}{kz}.
$$
This strictly increases from $1/(v-1)$ to infinity. Hence
$F_l=0$ up to that threshold. Beyond it,
$F_l=2\cosh z-2$ at the unique solution, which defines
a smooth interpolation in real length.

This last part is strictly concave for $1<v\le3$. Compare
the power series of $L_v$ and $F=2\cosh z-2$ in $z^2$.
For degrees $j\ge1$ the ratios of their coefficients are
$$
             \frac{\sum_{k\ge1}k^{2j}v^{-k}}{2(2j+1)} .
$$
They strictly increase. In fact the mean of $k^2$ with
weights $k^{2j}v^{-k}$ is at least
$(1+16/v)/(1+4/v)>5/3$ by using only $k=1,2$ at $j=1$,
while $(2j+3)/(2j+1)\le5/3$. Thus the ratio of the
derivative series is strictly increasing, by pairing indices
in its cross-multiplied derivative. This gives concavity of
$F$ as a function of $l$ on the bound side. We will compare
the flat part separately.

## Dimensionless limit and tolerances

Write $v=1+p/m$ with $p$ near three, $l=my$, $z=u/m$.
Then $m^{-1}L_v(u/m)$ tends locally smoothly to
$$
            y=\frac{\operatorname{artanh}(u/p)}{u},
                  \qquad 0<u<p .
$$
This follows directly by factoring out $1/m$ in the two
exponential differences and holds also for derivatives in
$p$. Its $u$ derivative is strictly positive by the power
series. Thus near $p=3,y=1$ the functions
$m^2 F_{my}$ converge smoothly to $g_p(y)=u^2$ via local
inversion. Here $g_p'>0$ and $g_p''<0$ strictly, since
$y=\sum_{j\ge0}(u^2)^j/[(2j+1)p^{2j+1}]$ has positive first
and second derivatives in $u^2$. Further,
$$
                     g_3(1)-g_3'(1)>0 .
$$
Indeed $u=3\tanh u$ at this point has positive solution
$u>2$, and with $d=3\operatorname{sech}^2 u<1/3$ differentiation
gives $g_3'(1)/g_3(1)=2d/(1-d)<1$.

Put
$$
 s=\tfrac12(F_{m+1}-F_{m-1}),\qquad
 h=\tfrac14(2F_m-F_{m-1}-F_{m+1}),\qquad
 \mu_*=F_m-(m+1)s.
$$
The smooth limit gives $s\sim g_3'(1)m^{-3}$,
$h\sim -g_3''(1)m^{-4}/4$ and
$\mu_*\sim(g_3(1)-g_3'(1))m^{-2}$ for the stated $p=3$.
Use the closed interval
$$
                    |\mu-\mu_*|\le(m+1)h .
$$
With $r=(F_m-\mu)/(m+1)$, strict concavity gives
$\mu-F_l+(l+1)r\ge h |l-m|$ for all lengths above threshold,
since each adjacent slope has slack at least $h$.
At or below threshold, $\mu+(l+1)r\ge\mu\gg hm$.
The no-wall sector and excited carrier numbers obey the
previous comparison, now with removal cost $F_m$ and
next-orbital cost at least $4/(m+1)^2$.
Finally the smooth convergence with one $p$ derivative gives
$\partial_p\mu_*=O(m^{-2})$ and $h\ge c m^{-4}$ uniformly
near $p=3$. Varying $p$ by a sufficiently small constant
times $1/m$ therefore preserves a common interval centered
at the original $\mu_*$ with width at least $c' m^{-3}$.
This proves the independent tolerances.

## Provenance

Codex (GPT-6), 2026-12-19. Analytic proof. The [rational
check](poly.py) uses signs of the path characteristic
recursion to enclose prices and gap margins at finite
lengths. Run `python3 poly.py` with the standard library,
about three seconds locally.
[Output](poly.txt).
