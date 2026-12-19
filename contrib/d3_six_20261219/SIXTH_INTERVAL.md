# A nonvanishing second crossover on the entire tuned interval

**[Proved, computer-assisted.]** For every
$0.0145\le p\le0.016$ take the [tuned parameters](README.md)
and $g_5=g_5^*(p)$. The [Wick contribution](SIXTH_BOUNDS.md)
to the sixth-order mass is strictly positive. The complete
mass at $g_6=0$ is positive as well. Thus the second row of
[(12)](SIXTH.md) applies across the interval when the extra
YX adjustment stops at degree five. The actual sixth-order
cancellation requires a negative correction.

## Reducing the parameter dependence

By the [degree and symmetry argument](FIFTH_BOUNDS.md)
the inserted fifth tuning has the same degree bound and
parity as a fifth coefficient. The sixth-order coefficients
before contractions are polynomials in $p,q$ of total
degree at most six with only even total degrees. This
includes the metric products in (15) and follows also
by counting spin insertions after removing pairs of hops.

For an ordered Majorana word $w$ of length $2k$ the
antiunitary acts by $(-1)^{k+\sum_{i\in w}i}$, with
indices starting at zero. Opposite-species bilinears
are therefore even in $q$. The quartics with even
index sum are even in $q$ and those with odd index
sum are odd in both $p$ and $q$. Divide just the latter
by $pq$. After this operation all quartics and the
direct mass are polynomials of degree at most three
in $p^2$, since $q^2$ is affine in $p^2$. Evaluate
at $p=0.0145,0.015,1/64,0.016$ and use Newton
interpolation in the squared variable. The previously
verified [fourth-order forms](CERTIFICATE.md) require
only two nodes.

## Integrating by substitution

We also obtain an elementary formula for each of the
[three integrals](SIXTH_BOUNDS.md#full-sixth-tuning-at-one-point).
Let $x=\cos k_0$, $b=2CH$, $y$ the positive denominator
in $J_j$ and
$$
 y_0=\sqrt{((F-D)/2)^2+(H-C)^2},\qquad y_1=-(F+D)/2.
$$
The second identity uses the determinant equation at
$k_0$ and $F+D<0$. Integrate in $\cos k$ from $-1$ to
$x$ with density $1/y$. Set
$$
 r={1+x\over y_0+y_1},\qquad
 y=y_0+b r u,\qquad 0\le u\le1 .
$$
The density becomes $2r\,du$ and $\cos k=-1+\alpha u+\beta u^2$
with $\alpha=2y_0r,\ \beta=b r^2$. Define
$m=\alpha/2+\beta/3,\ s=\alpha^2/3+\alpha\beta/2+\beta^2/5$.
Integrating the three polynomials $1,z\mapsto2z,z\mapsto4z^2-1$
from the sine multiples gives
$$
 (J_1,J_2,J_3)=2r(1,\,2(m-1),\,3-8m+4s).
$$
All interval operations use this expression. The
[quadrature](sixth_wick_bounds.py) gives an independent
evaluation of the same contractions at the four nodes.
## Verification

Using 1024 closed intervals of equal width in $p$ gives
$$
 1500<\text{Wick contribution}<23900,\qquad
 -66782800<g_6^*<-66763200 .
$$
Both inequalities are tested in ball arithmetic before
any conversion of the extrema for display.

After the [central and pure calculations](SIXTH_BOUNDS.md),
run `python3 sixth_interval.py --generate` with
[these packages](requirements.txt) to reproduce the
other nodes at [0.0145](sixth_145.txt), [0.015](sixth_150.txt),
[0.016](sixth_160.txt) and the [interval test](sixth_interval.txt).
It takes about three minutes. Run
`python3 sixth_interval.py` without the flag to test the
stored balls in under one second. [Source](sixth_interval.py).

Codex GPT-6, 2026-12-19. No independent review.
