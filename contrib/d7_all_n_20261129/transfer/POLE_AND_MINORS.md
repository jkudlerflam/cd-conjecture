# Finite-path pole and a sign-changing heat minor

November 29, 2026. **[Proved]** Fix $n\ge2$ and $w>0$. For
$\lambda=2w\cos[\pi/(n+2)]$ and $a=\lambda+\delta$ with
$\delta\downarrow0$, the physical leading transfer has exactly two
divergent singular values, of orders $\delta^{-3}$ and $\delta^{-1}$.
Every other singular value is bounded at this fixed $n$. The leading
rank and the nonuniformity in $n$ matter when choosing the carrier
gap for a larger-cell search.

## The two divergent directions

For the notation and the physical endpoint truncation see the
[Gram identity](README.md). The largest path eigenvalue $\lambda$
is simple. The finite exponential expansion of $g_r$ has the form

$$
 g_r(t)=e^{\lambda t}(A_rt+B_r)+
 O_{n,w}((1+t)e^{\lambda_1t}),\qquad \lambda_1<\lambda .
$$

The residue of the path endpoint resolvent at $\lambda$ is
$c_r=v_0v_r$, with $v$ the normalized positive path ground
vector for $C$. Thus $A_r=c_r^2>0$ and $A_{n-i}=A_i$.
Expanding $w^{2r}D_{n-r}(z)^2/D_{n+1}(z)^2$ through its
simple-pole coefficient gives

$$
 \frac{B_r}{A_r}
   =2\,\frac{D'_{n-r}(\lambda)}{D_{n-r}(\lambda)}
       -\frac{D''_{n+1}(\lambda)}{D'_{n+1}(\lambda)} .
$$

This decreases strictly in $r$. For $1\le m\le n$ all
$D_m(\lambda)>0$, since the top eigenvalue of every proper
subpath is below $\lambda$. At $\lambda$ and in its neighbourhood
the quantities $u_m=D_m/D_{m-1}$ are positive.
$u_1(z)=z$ and $u_m=z-w^2/u_{m-1}$ give
$u'_m=1+w^2u'_{m-1}/u_{m-1}^2>0$. The difference of
the logarithmic derivatives of $D_m$ and $D_{m-1}$ is
$u'_m/u_m>0$, proving the assertion.

For $0\le i<n$ put $A_L(i)=A_{n-i}$, $B_L(i)=B_{n-i}$ and
$A_R(i)=A_i$, $B_R(i)=B_i$. The two rectangular matrices
$F_L=[A_L\ B_L]$ and $F_R=[A_R\ B_R]$ both have rank two by
strict monotonicity. Integrating the top exponential exactly gives

$$
 -T= F_L
 \begin{pmatrix}
   1/(4\delta^3)&1/(4\delta^2)\\
   1/(4\delta^2)&1/(2\delta)
 \end{pmatrix}
 F_R^T+O_{n,w}(1).
$$

The error is bounded in operator norm because every remaining
product has at least one factor with exponential growth rate
$\lambda_1$ or less. The middle matrix has determinant
$1/(16\delta^4)$. Its top singular value has order
$\delta^{-3}$ and its second has order $\delta^{-1}$.
The two full-rank outer factors change these by multiplicative
constants bounded above and below at fixed $n,w$. The additive
bounded error preserves those orders by the singular-value
perturbation inequality and bounds the third and lower
singular values.

In particular

$$
 \lim_{\delta\downarrow0}\delta^3 T=-A_L A_R^T/4 .
$$

If $\delta^3 M$ converges, the limiting rescaled symbol has
rank-one hopping. Its determinant has Laurent degree at most one.
If it vanishes identically, flat levels can support additional
crossings on smaller energy scales. Even with a nonflat limiting
determinant, a multiple zero may split in a finite-detuning symbol.
This argument counts the isolated roots of the limiting symbol
only. It does not control a simultaneous $n\to\infty$ limit with
closing path level spacings.

For the small-case checks the predicted constants for the
Frobenius norm and the second exterior power are

$$
 \lim\delta^3\|T\|_{\rm F}=\frac{\|A_L\|\|A_R\|}{4},\qquad
 \lim\delta^4\|\wedge^2 T\|_{\rm F}
 =\frac{\|A_L\wedge B_L\|\|A_R\wedge B_R\|}{16}.
$$

At $n=2,3$, with $w=1$ and $\delta=10^{-6}$, both scaled
quantities are within $7\times10^{-6}$ in relative error of their
respective limits. The script uses the finite spectral sums at 90
decimal digits. The $n=3$ ratio
$\|\wedge^3T\|_{\rm F}/\|\wedge^2T\|_{\rm F}$ is about $0.001214$
there. These values are diagnostics of the proved fixed-cell
asymptotics. The independent [exact and numerical outputs](small_checks.json)
record all detunings.

## The temporal kernels fail total positivity of order three

The full Gram matrix is positive definite. One might try to prove
all its minors positive by first showing that the continuous kernel
$(t,r)\mapsto g_r(t)$ is strictly totally positive. This intermediate
claim already fails for the path with $n=4$, $w=1$ and columns
$r=0,1,2$.

At times $t_i=\tau(i+1)$ with $i=0,1,2$, the first three distinct
powers $t,t^3,t^5$ give a positive determinant for sufficiently small
$\tau>0$ by the Vandermonde formula. At late times write $t_i=T+i$
and take $T\to\infty$. Let $A_{u,r}$ and $B_{u,r}$ be the slopes and
constants multiplying $e^{\lambda_u t}$, where $\lambda_0=\sqrt3$,
$\lambda_1=1$ and $\lambda_2=0$. Set $b_r=B_{0,r}/A_{0,r}$ and
$c_r=A_{1,r}/A_{0,r}$. Up to a positive common multiple and an
additive constant, the row $b$ is

$$
 (5\sqrt3,\;4/\sqrt3,\;0).
$$

For instance the three $D'_{4-r}/D_{4-r}$ at $\sqrt3$ are
$(6\sqrt3,7/\sqrt3,\sqrt3)$, and the same constant can be subtracted
from each column. The path eigenvectors give $c_r$ proportional
with positive coefficient to
$\cos^2((r+1)\pi/6)$, or $(3/4,1/4,0)$. Therefore

$$
 \operatorname{sgn}\det
 \begin{pmatrix}B_{0,0}&B_{0,1}&B_{0,2}\\
 A_{0,0}&A_{0,1}&A_{0,2}\\ A_{1,0}&A_{1,1}&A_{1,2}\end{pmatrix}
 =\operatorname{sgn}\left(-\frac{3}{4\sqrt3}\right)=-1 .
$$

After extracting $e^{\lambda_0 t_i}$ from the three time rows, the
first nonvanishing time determinant has columns
$1,t,t e^{-(\lambda_0-\lambda_1)t}$. Its sign is positive at
$T,T+1,T+2$. Indeed the second finite difference of
$t e^{-dt}$ there is
$e^{-dT}[T(1-e^{-d})^2+O_d(1)]$ with $d=\lambda_0-\lambda_1>0$.
Replacing the last column by $e^{-dt}$ costs a factor $O(1/T)$.
Contributions involving two lower exponentials or an eigenvalue
below $\lambda_1$ are exponentially smaller, up to powers of $T$.
The coefficient matrix above thus gives a negative late-time minor.
The sign reversal is unaffected by any common factor $e^{-at_i}$ on
each time row.

The [small check](check_transfer.py) obtains positive and negative
determinants at $(.02,.04,.06)$ and $(30,31,32)$ respectively.
The early- and late-time proofs establish the change of sign
independently of those floating examples. This refutes a temporal
total-positivity argument. The signs of all minors of the *integrated*
Gram for general masses and $n$ remain open.
