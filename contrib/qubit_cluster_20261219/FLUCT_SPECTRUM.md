# The oscillator spectrum in the occupied interval

**[Proved.]** Use the [zero-temperature conditional state](FLUCT_BOUNDARY.md)
after taking the qubit fluctuation limit. With $L=ml$,
assign an entanglement energy to each nonvacuum oscillator,
$$
       \epsilon_j=\log\frac{\nu_j+1}{\nu_j-1}.
$$
These are the steps in minus log probability of the geometric
factors. They are unrelated to the microscopic time scale.
For every fixed $0\le a<b<\infty$,
$$
 \lim_{L\to\infty}\frac{\#\{j:a\le\epsilon_j\le b\}}{\log L}
                      =\frac{b-a}{\pi^2}.                       \tag{LIS1}
$$
For each fixed Rényi order $0<r\le\infty$, including the
von Neumann value by continuity at one, the full conditional
entropy obeys
$$
 \lim_{L\to\infty}\frac{S_r(\sigma)}{\log L}
                    =\frac{1+r^{-1}}6 .                         \tag{LIS2}
$$
At order two we also have
$S_2(\sigma)=\tfrac14\log L-\tfrac12\log\log L+O(1)$.
These are statements about the conditional Gaussian state.
Microscopic transfer requires additional control of the
number blocks and any coherences.

## Inverting the log determinants

Set $x_j=1-\nu_j^{-2}=\operatorname{sech}^2(\epsilon_j/2)$
and discard zero $x_j$. With $w=u^2/(1-u^2)$,
[(LIL5)](FLUCT_LONG.md#computing-the-coefficient) at $u$ and
zero gives for fixed $w\ge0$
$$
  \frac1{\log L}\sum_j\log(1+w x_j)
        \longrightarrow \frac2{\pi^2}\operatorname{arsinh}^2\sqrt w.
                                                                    \tag{LIS3}
$$
The same right side is
$\frac2{\pi^2}\int_0^\infty\log(1+w\operatorname{sech}^2 y)\,dy$
by differentiating in $w$ and substituting $\tanh y$.
Thus the finite measures $\sum_j x_j\delta_{x_j}/\log L$
on $[0,1]$ converge weakly to the image of
$\frac2{\pi^2}\operatorname{sech}^2 y\,dy$ under $x=\operatorname{sech}^2 y$.
Indeed their masses are bounded by (LIB1), and for any
subsequential limit the tests $\log(1+w x)/x$ extended
at zero identify every moment by Taylor expansion. Polynomial
density proves uniqueness. Removing the weight on intervals
away from zero gives (LIS1), since the limiting measure has
no atoms, including at $x=1$.

The other endpoint identity from (LIL5) is
$$
 \frac1{\log L}\sum_j -\log(1-x_j)\longrightarrow
    \frac12
    =\frac2{\pi^2}\int_0^\infty -2\log\tanh y\,dy.                \tag{LIS4}
$$
Here use $\log(mV/p)=\log\log L+O(1)$ from that proof.
For the last integral subtract the two logarithmic series
in $e^{-2y}$ and sum the odd inverse squares. Thus the
logarithmic weight at $x=1$ is uniformly integrable in
the limit, by truncation and weak convergence. This excludes
a missing entropy contribution from arbitrarily soft modes.
Also $S_2(\sigma)=\sum_j\log\nu_j=F_L(0)/2$ by the geometric
law, giving the asserted sharper formula.

## Every positive power at the other end

We strengthen (LIB1) to
$$
                 \sum_j x_j^\delta\le C_\delta\log L
                        \qquad(\delta>0,\ L\ge2).                \tag{LIS5}
$$
We give the approximation detail since a single trace bound
on the boundary operator only handles some orders. Use the
factorization and the Laplace integral for $C$ in
[the two-cut proof](FLUCT_BOUNDARY.md#across-both-cuts).
On either cut the weighted rank-one kernel is the product
of $e^{-r z}$ on the two sides, with $z$ distance from the
cut, multiplied by the two inverse square-root weights.
It is integrated against $r\,dr/(\pi\sqrt{1-r^2})$.

On $h/2\le r\le h$, $h=2^{-k}$, replace the **interior**
exponential by its Taylor expansion in $r$ about $3h/4$
through degree $M-1$. The integrated operator has rank at
most $M$ since only $M$ interior vectors occur.
For complex $r$ on the circle of radius $h/2$ about $3h/4$
the weighted interior norm is bounded by
$C\min(L,h^{-1})$ by the same real integral with decay rate
$h/4$. The Hilbert-valued Cauchy estimate bounds the
remainder by $C2^{-M}\min(L,h^{-1})$ on the real subinterval.
Thus the summed trace norm error over retained dyadic
intervals is $O(2^{-M}\log L)$ using the exterior norm
in (LIB3)'s proof.

Retain intervals down to a lower endpoint just below
$2^{-2M}/L$. The discarded part costs $O(2^{-M})$ in
trace norm by integrating the small-$r$ bound there.
Both exterior halves and the bounded maps in the
factorization give an approximation to $C$ of rank at
most $K_M=\lceil C_0 M(\log L+M)\rceil$ with trace norm
error at most $C_1 2^{-M}\log L$, for $M\ge1$.
The singular value at index $2K_M$ is consequently at
most $C_2 2^{-M}$, by the singular value variational
principle applied to the error after a rank-$K_M$ shift.
The initial $2K_1$ values are at most one. Summing the
$2\delta$ powers over consecutive groups up to $2K_{M+1}$
gives (LIS5), since the $\sqrt{x_j}$ are precisely the
nonexceptional singular values.

## Rényi integral

In a geometric mode of step $\epsilon$ the entropy is
$$
 g_r(\epsilon)=\frac{\log(1-e^{-r\epsilon})
                     -r\log(1-e^{-\epsilon})}{r-1}
$$
with the limits at one and infinity. At small $\epsilon$
this is $O_r(1+|\log(1-x)|)$, and at large $\epsilon$
it is $O_{r,\delta}(x^\delta)$ for any
$0<\delta<\min(1,r)$. Use (LIS4) for the first tail
and (LIS5) at exponent $\delta/2$ for the second. At
fixed $L$ the entropies add over the modes by the
product probabilities, with convergence also for $r<1$
by these bounds or by summing over finite-support
configurations. Hence (LIS1) gives
$$
 \lim_{L\to\infty}\frac{S_r(\sigma)}{\log L}
       =\frac1{\pi^2}\int_0^\infty g_r(\epsilon)\,d\epsilon.
$$
Expanding each log gives
$\int_0^\infty\log(1-e^{-r\epsilon})\,d\epsilon=-\pi^2/(6r)$.
This proves (LIS2), with the same calculation by the limits
or direct integration at one and infinity.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
