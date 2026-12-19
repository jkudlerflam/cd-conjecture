# The logarithmic coefficient from a half-mesh shift

For $1\le L\le U$ let $H$ be the real matrix on indices
$L,\dots,U$ with $H_{ij}=1/[\pi(i+j)]$. Suppose a contraction
$C$, after unitary row and column changes and possible
zero padding, satisfies
$$
             \|C-H^{\oplus d}\|_{\rm HS}\le M.
$$
Here $d,M$ are fixed and $T=\log((U+1)/L)$. Then for
every $\eta>0$ there is $0<q<1$ depending only on $d,\eta$
such that
$$
  -\log\det(I-q CC^\dagger)
                \ \ge\ (d/4-\eta)T-O_{d,M,\eta}(1).           \tag{3}
$$

## Integral comparison

Use piecewise constant unit vectors on unit intervals
$[i,i+1)$ to embed $H$ and extend by zero. Compare to
the integral kernel $1/[\pi(x+y)]$ on $[L,U+1]^2$.
On square $i,j$ the difference is bounded by
$2/[\pi(i+j)^2]$. Its squared integral summed over all
squares is bounded uniformly. The unitary logarithmic
change $f(x)\mapsto e^{s/2}f(e^s)$, followed by translation
of the interval, turns the integral operator into $K_T$
with kernel
$$
  h(s-t)=\frac{1}{2\pi\cosh((s-t)/2)},\qquad 0\le s,t\le T .
$$
This operator has norm at most one since $\int h=1$,
and Hilbert-Schmidt norm $O(\sqrt T)$.

Consequently for every fixed integer $k\ge1$,
$$
 \operatorname{Tr}(CC^\dagger)^k
    = d\operatorname{Tr} K_T^{2k}+O_{k,d,M}(1+\sqrt T).
$$
Indeed compare the two products one factor at a time,
using the Hilbert-Schmidt norm on the changed factor
and a second one, and operator norm on the others. The
same comparison applies on distinct input and output
spaces after the two unitary changes. A rectangular
matrix can first be padded by zeros.

In the cyclic integral for the trace fix the first point
and integrate the remaining $2k-1$ differences from it.
Writing $y_1=y_{2k+1}=0$, the available interval for
the first point has length $(T-\max y_j+\min y_j)_+$.
Replacing this by $T$ costs $O_k(1)$, since the span is
bounded by the sum of successive absolute differences
and $\prod_{j=1}^{2k}h(y_j-y_{j+1})$ has finite first
moments. Thus
$$
 \operatorname{Tr}K_T^{2k}
     =T c_{2k}+O_k(1),\qquad
 c_{2k}=h^{*2k}(0)=\frac1{2\pi}\int_{\mathbb R}
                                  \operatorname{sech}^{2k}(\pi x)\,dx .
$$
For the Fourier transform integrate $e^{-ixs}h(s)$ on
a rectangle of height $2\pi i$. The top contributes
$e^{2\pi x}$ times the bottom, the vertical sides vanish
in the limit, and the pole at $i\pi$ contributes $2e^{\pi x}$.
This gives $\widehat h(x)=\operatorname{sech}(\pi x)$.

## Summing the coefficients

By monotone convergence,
$$
 \sum_{k\ge1}\frac{c_{2k}}k
  =\frac1{2\pi}\int_{\mathbb R}
       -\log(1-\operatorname{sech}^2(\pi x))\,dx
  =\frac{2}{\pi^2}\int_0^\infty\log\coth y\,dy=\frac14.
$$
For the final integral expand in $e^{-2y}$, giving
$\sum_{j\ge1,\ j\ {\rm odd}}j^{-2}=\pi^2/8$ by Parseval
for the sign of $\sin x$. Now choose a finite cutoff $k_0$
and then $q<1$ so $d\sum_{k\le k_0}q^kc_{2k}/k>d/4-\eta/2$.
The first $k_0$ terms of the log determinant series give
a lower bound since $CC^\dagger\ge0$ and $q<1$.
Absorb the resulting $O(1+\sqrt T)$ into $\eta T/2$
plus a constant. This proves (3), including bounded $T$.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
