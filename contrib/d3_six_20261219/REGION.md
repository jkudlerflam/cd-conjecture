# Exact six-mode region for the fixed qutrit contacts

**[Proved, computer-assisted.]** Keep $b=3/4,d=7/25$,
the static price range and the [same tuning equations](README.md)
with $p>0,q>0$. The **entire** region with six transverse
modes of the leading chain is $p_0<p<p_\pi$ where
$$
 \begin{aligned}
 p_0 & = 0.01425837474616564162742391\ \pm 1.47\cdot10^{-27},\\
 p_\pi & =0.01689493414992670049400641\ \pm 2.60\cdot10^{-27}.
 \end{aligned}
$$
In this region each fixed point has the [physical
comparisons](SIXTH.md) with $50000<g_5^*<65000$ and
$-66800000<g_6^*<-66730000$. The contraction part of
the sixth mass is **zero at exactly one point**, even
though it is positive on the [original closed interval](SIXTH_INTERVAL.md).
The sixth tuning itself has exactly one minimum.

## Counting all transverse modes

Write $u=p^2$, $H=H'$. By the [intercell forms](CERTIFICATE.md)
write
$$
 q^2=a+b_1u,\qquad D=d_1pq,\quad F=f_1pq,\qquad
 H=l+r u,\quad C=c .
$$
Here $a,b_1,r>0$ and $c,d_1,f_1<0$. All values come from
the same finite open matrices at two nodes, since $q^2$
is affine with nonzero slope and $D,F$ are proportional
to $pq$. The nonzero $q^2$ coefficient in the tuning equation
is constant in $p$, so this construction defines $q$
at every positive $p$. The signs and the tests below
use balls. At $\sigma=1,-1$ the determinant bracket
in (3) is
$$
 Q_\sigma(u)=(d_1f_1 b_1-r^2)u^2+
       (d_1 f_1 a-2r(l+\sigma c))u-(l+\sigma c)^2 .
$$
Each has strictly positive leading coefficient and
negative constant. Define $p_0,p_\pi$ as the positive
square roots of their unique positive roots in that
order. The bracket is affine in $\cos k$. Hence it
has a simple interior root on the positive half-circle
exactly between these values of $p$, with positive
sign at zero. Outside the closed interval only the
four linear endpoint modes remain.

At either boundary let $k_*=0,\pi$ be the colliding
endpoint and $\sigma=\cos k_*$. The bracket at
$k=k_*+s$ is $cH\sigma s^2+O(s^4)$. Divide by the
other eigenvalue $D+F+O(s^2)$ of the matrix inside
the factor $-4\sin k$ of the doubled symbol.
The two dispersions at that endpoint are
$$
 -4\sigma(D+F)s+O(s^3),\qquad
 -{4cH\over D+F}s^3+O(s^5).
$$
The other endpoint retains two linear modes.
The cubic zero excludes these boundary points from
the transverse comparison.

## Second adjustment and cancellation point

Apply the [same interpolation](SIXTH_INTERVAL.md).
On the open region the interior zero remains simple.
All structural and physical reduction arguments use
the static gap, fixed finite controls, the signs of
the two endpoint brackets and transversality. These
hold at each fixed interior point. No estimate uniform
up to the cubic boundary is inferred.

For the parameter check, differentiate the elementary
expressions of the interpolation proof by truncated
power series in $p$ to order two. This uses the analytic
continuation of the **expressions** for the contractions
on the slightly larger closed interval $[0.01425,0.0169]$.
The formulas use $H>2$, $p,q>0$, and positive square
roots throughout. Only inside the six-mode region do
we identify these expressions with the stated sea
contractions. Ball evaluation on 1024 closed pieces
checks the two tuning bounds and
$$
 W'(p)>0,\qquad W''(p)<0,\qquad (g_6^*)''(p)>0
$$
for the Wick mass contribution $W$. Endpoint signs
and 65 bisections give the following unique solutions.

| Condition | $p$ | Absolute error at most |
|---|---:|---:|
| $W=0$ | 0.0144413694997407642656 | $5\cdot10^{-23}$ |
| $(g_6^*)'=0$ | 0.0144805453513146316841 | $5\cdot10^{-23}$ |

At the first point the explicit bilinear part alone gives
the correct mass at $\pi$. The statement concerns this
single linear functional of the contraction, and leaves
other interactions in the spin theory.

Run `python3 region.py` in under one second with
[these packages](requirements.txt) after the
[cluster calculations](SIXTH_INTERVAL.md#verification).
See [source](region.py), [shared formulas](sixth_interval.py)
and [output](region.txt). Derivative extrema are rounded
for display. All sign tests use ball comparisons.

Codex GPT-6, 2026-12-19. No independent review.
At $p_0$ the [fifth-order unfolding](CUBIC.md)
produces four moving roots with equal leading speeds,
using the original schedule.
