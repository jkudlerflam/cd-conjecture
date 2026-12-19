# Which directions survive an arbitrarily fast signed wall?

**[Proved.]** Take the weak-read derivative of the
[signed reflected walk](MIRROR_SIGNED.md) on $n=2r$
bits. Write $D=-2m$ and $b$ for the second wall gap.
The following analysis allows both $D,b\to\infty$,
with **no bound on their ratio**. The $r$ signed
thresholds in the first half of the rescaled Gram
separate from each other by diverging factors.
The direction that becomes singular at each of them
has a nonvanishing signed coupling to the first
reflected correction. We will need both conclusions
to control actual Bloch zeros when the wall gap varies.

## Resolving the initial time layer

Use the symbols $T,E,p,\phi,c_i,L_i$ of [(19)](MIRROR.md)
and put
$$
 \begin{aligned}
 u_i(s)&=[e^{-s(T-E)}]_{0i},\qquad A_i=-D^i c_i,\qquad
              A_i\to a_i=\phi_i/\phi_0>0,\\
 F(s)&=(1-e^{-Ds})u_0(s),\qquad
              f_i(s)=D^i L_i(s)/p=A_i F(s)-w_i(s),\\
 w_i(s)&=D^i\int_0^s e^{-Dy}\left[
    u_i(s-y)u_{i-1}(y)+u_{i-1}(s-y)u_i(y)\right]dy .
 \end{aligned}                                                   \tag{24}
$$
Here $u_i$ denotes a heat entry throughout this note.
The identity is the first-order heat insertion on
edge $i$ and the two endpoint terms of (19).
In ordinary time $L^2$, including any fixed polynomial
weight, $f_i\to l_i/p=:h_i$ by the separated-pole
proof there. In particular
$h_i(s)=a_i u_0(s)-u_i(s)$. Individual $w_i$ need
not decay at infinity.

Put
$$
 q=D/b,\quad \theta=q/(1+q),\quad
 \gamma=\theta/b,\quad s_0=1,\quad
       s_i=\gamma^i/\theta\quad(i\ge1).
$$
For the weighted integral with $e^{-bs}$ use $s=x/b$.
Along any sequence on which $q$ has a limit in
$[0,\infty]$, in $L^2(e^{-x}dx)$ we have
$$
 \begin{aligned}
 F(x/b)/\theta&\to f_*(x),\\
 w_i(x/b)/\gamma^i&\to w_{*,i}(x).
 \end{aligned}
$$
At finite $q$ the first limit is $(1-e^{-qx})/\theta$
with value $x$ at $q=0$. The second is the integral
$$
    (1+q)^i\int_0^x e^{-qy}
       \frac{(x-y)^i y^{i-1}+(x-y)^{i-1} y^i}
                         {i!(i-1)!}\,dy .
$$
At $q=\infty$ the limits are $1,x^i/i!$, respectively.
Indeed $u_j(t)=t^j/j!+O(t^{j+1})$ by the shortest
path, and $|u_j(t)|\le C_j t^j$ on the entire half-line
by contraction for $t\ge1$. When $q\ge1$, use
$z=qy$ in the integral for an integrable exponential
in $z$ with a polynomial in $x$ as bound after
integration. For $q\le1$ ordinary polynomial bounds
suffice. This gives domination and the asserted
limits. They are linearly independent for each
limiting $q$, by their successive orders at zero,
$1,2,4,\ldots$ in degree at finite $q$ and
$0,1,2,\ldots$ at infinity.

## The first half of the Gram

Write $f=(f_1,\ldots,f_r)^t$ and
$$
       A=\int f f^t,\qquad C=\int e^{-bs} f f^t .
$$
The positive definite matrix $A$ converges to the
ordinary Gram of the $h_i$. Change the first $r$
functions by the uniformly invertible transformation
$$
         f_r/A_r,\qquad f_i-(A_i/A_r)f_r,\quad 1\le i<r .
$$
At $x/b$ divide them by $\theta s_i$ in list order,
starting at index zero. The new list has independent
limits $f_*,-w_{*,1},\ldots,-w_{*,r-1}$ by (24).
Consequently in this basis $C$ is comparable in form
to the diagonal with entries
$$
                 t_i=\theta^2 s_i^2/b,\qquad 0\le i<r .
$$
Constants are uniform by subsequences. The roots
$\eta_j$ of $\det(A-\eta C)$ in increasing order,
indexed **from zero** here, obey
$\eta_j\asymp t_j^{-1}$ by min-max. Since
$s_{i+1}/s_i\to0$, their successive ratios diverge.
In particular the pencil is simple in this regime.

## No loss of the splitting coefficient

Choose a kernel vector $v_j$ at $\eta_j$ normalized
by $v_j^t A v_j=1$. Along subsequences let
$v_j\to v$ and write $H_v=\sum_{i\le r} v_i h_i$.
Then
$$
 H_v\in V_j\ominus V_{j+1},\quad
 V_j=\{H\in\operatorname{span}(h_1,\ldots,h_r):
                     H^{(i)}(0)=0,\ 0\le i<j\},                 \tag{25}
$$
with ordinary time inner product. Indeed the
coordinates of $v_j$ as coefficients of the changed
list at all indices $i<j$ tend to zero, by
$v_j^t C v_j=1/\eta_j=O(t_j)$ and the diagonal
comparison. The limiting functions at indices
$i\ge1$ in the changed list are
$-u_i+(a_i/a_r)u_r$, of exact order $i$ at zero.
Thus the limit lies in $V_j$. All the limits are
orthonormal by symmetry of the pencil, which proves
(25) by the nested dimensions.

Define the extra function and its limit by
$$
   Z=f_{r+1}-(A_{r+1}/A_r) f_r,\qquad
   Z_*=h_{r+1}-(a_{r+1}/a_r) h_r .
$$
Then at every such limit
$$
   v_r \int_0^\infty H_v(s) Z_*(s)\,ds>0,\qquad
 \sqrt{\eta_j}\,\|Z\|_{L^2(e^{-bs}ds)}\longrightarrow0.           \tag{26}
$$
Here $v_r$ is the last component of the limiting
vector. For the second statement the common $F$
cancels, leaving norm at most $C'\theta s_r/\sqrt b$
by (24). Use $\eta_j\asymp 1/t_j$.

For the first, the positive evaluation determinants
in [the signed-window proof](MIRROR_SIGNED.md#a-strictly-oriented-family-of-functions)
stay positive when successive times coalesce into
derivative rows in increasing order, including at
zero. In the Cauchy–Binet proof each normalized
exponential determinant has nonzero confluent
limit by the zero count **with multiplicities**
from Rolle induction. Its sign is unchanged.

The function $H_v$ has at least $r-1-j$ positive
sign changes. Otherwise with $l$ changes use a determinant test
from the first $j+2+l$ functions,
placing $j+1$ zeros at time zero followed by the
change points. This gives a member of $V_{j+1}$
with strictly signed pairing, contradicting (25).
The confluent zero count forces exactly $j$ zeros
with multiplicity at zero and $r-1-j$ simple interior
zeros. It also forces $v_r\ne0$, and the final sign
of $H_v$ is the sign of $v_r$ by the determinant
test at these $r-1$ zeros. Now use $j+1$ zeros at
zero and the same interior changes in the first
$r+1$ functions, normalizing the coefficient of
$h_{r+1}$ to one. Its inner product with $H_v$ has
sign $v_r$. Its difference from $Z_*$ belongs to
$V_{j+1}$ since $Z_*=-u_{r+1}+(a_{r+1}/a_r)u_r$
has order $r$. This proves (26). The positive
quantity is independent of the sign chosen for
the normalized vector, so it is bounded away from
zero at fixed $n$.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
