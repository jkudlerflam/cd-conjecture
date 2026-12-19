# A second-order formula for the sum of two fast bonds

**[Proved.]** Continue with the qubit notation of
[(68)](PACKETS.md), taking $|h|\le\gamma=p^2\lambda$.
The following sharper projected estimate gives an
absolutely summable kernel **without** division by
$\lambda$. Take any slow $C$ of norm and $J$ commutator
norm at most a fixed constant. Then
$$
 \begin{split}
 P(A_j+A_{j-1}+2s) C P
     &=-g\,P\{C,R_j\}P+O(p^{3/2}),\\
 R_j&=\sum_{l\in\mathbb Z} r_l B_{j-l},\qquad
 r_l=\int_0^\infty (b_l(u)+b_{l-1}(u))\,du ,
                      \quad \sum_l |r_l|\le C_0 .              \tag{88}
 \end{split}
$$
The coefficients $b_l(u)$ are those of (59). In
particular $r_l=r_{1-l}$ by evenness. The error
is in operator norm uniformly in the site and the
stated bounds on the slow insertion.

## Cancellation before the integration

In the [normal-ordering proof](RESPONSE.md#the-logarithmic-contraction)
the sum of the two centred bonds is the normally
ordered product from $-i y_j(y_{j+1}-y_{j-1})$.
Thus use $a=a_j(u)$ and
$b=a_{j+1}(u)-a_{j-1}(u)$ for the pair. For $v=1+u$
and $0\le u\le1/p$, (58) and (69) give
$$
 \begin{array}{ll}
 \|a\|+\|[J,a]\|\le C_0 v^{-1/2},&
                     \|aP\|\le C_0\sqrt p,\\
 \|b\|+\|[J,b]\|\le C_0 v^{-3/2},&
                     \|bP\|\le C_0 p v^{-1/2}.
 \end{array}
$$
For the last estimate, start the imaginary-time
identity of (58) at $u$, giving the terminal error
$O(p^{3/2})$ and $O(p\int_u^{1/p}(1+t)^{-3/2}dt)$.
Both are bounded as claimed.

The normal terms now cost $O(p^{3/2})$ with $C$
between the two fields. The terminal pair costs
$O(p^2)$. In the integral of the commutator with
$G$ the outer projections give the factor $2p/\lambda$.
Put $b$ on the right. The projected product costs
$O(p/v)$, so this part is $O(p^2)$. For the $J$
commutator the term with $[J,C]$ and the term
with $[J,a]b$ each also have integrand $O(p/v)$
before the prefactor $p$. Reordering $a[J,b]$
leaves a product bounded by $C_0\sqrt p\,v^{-3/2}$
once its anticommutator has been retained.
These errors cost $O(p^{3/2})$ in total.

The retained contraction is the sum of the two
single-bond ones, since the annihilators anticommute.
Its kernel through $1/p$ is
$\lambda(K_l+K_{l-1})$. The [integrable derivative
bound](PACKETS.md#two-discrete-derivative-estimates)
gives $\sum_l|b_l(u)+b_{l-1}(u)|\le C_0 v^{-2}$,
so completing the integral to infinity costs only
$O(p^2)$ with the outside factor. Add the adjoint
calculation for $C^\dagger$ to obtain (88).

## Application to a low-momentum commutator

Use $x(f)=\sum_j f_j x_j$ with $\|f\|_2\le1$,
supported within $K\lambda$ of zero at any fixed
$K$. Suppose $\|D f\|_2=O(1/\lambda)$ for the
[alternating derivative](GAP.md#alternating-derivative).
Write $D_a$ for the ordinary derivative in (80).
For bounded slow $T$ with bounded $J$ commutator,
$$
 \begin{aligned}
 P[H,x(f)]T P
   ={}& i h P x(D_a f)T P
           -2i\gamma P x(D f)T L_0 P\\
     &+2i g^2 P\sum_j f_{j-1}\{x_j T,R_j\}P
                                     +o(p^2) .                  \tag{89}
 \end{aligned}
$$
Here require $\|[L_0,T]\|=o(1)$ as well. The
version with $T$ on the left uses $T x_j$ throughout,
leaving the common $L_0$ on the right.

Indeed apart from the detuning the coefficient
at $2ig x_j$ is exactly
$$
 (f_{j+1}+f_{j-1})(A_j+s)
                 -f_{j-1}(A_j+A_{j-1}+2s).
$$
For the second part use (88) with total error
$O(p^{5/2}\sqrt\lambda)$. For the first use (68)
on the normalized derivative packet. Its error
after rescaling is $O(p^2/\lambda)$. Replace $L_j$
by $(-1)^j L_0$ at cost
$O(\gamma\|D f\|_2\sqrt\lambda\,\log(2+\lambda)/\lambda)$
by (70). Commuting the common $L_0$ to the right
costs $o(\gamma\|D f\|_2)$ by the stated extra
condition and the packet commutator bound in
(74). This proves (89).

For $T=I$ put $u_j=(-1)^{j(j-1)/2}x_j$ and
$F_j=(-1)^{j(j-1)/2}f_j$. The sum in (89)
has the simpler **odd cubic** form
$$
 \begin{split}
 \sum_j f_{j-1}\{x_j,R_j\}
       &=2\sum_{l\ge2}(-1)^{l-1} r_l
                             \sum_j F_{j-1} Y_{j,l},\\
 Y_{j,l}&=i u_j(u_{j-l}u_{j-l+1}-u_{j+l-1}u_{j+l}).
 \end{split}                                                     \tag{90}
$$
In fact $l=0,1$ give zero by the anticommutator.
The gauge sends $B_k$ to $(-1)^k i u_k u_{k+1}$
and the signs from $f_{j-1}x_j$ multiply to
$(-1)^{j-1}$. Pair $l$ with $1-l$ to get the
difference in (90). For each $l$ the inner sum
has norm bounded independently of $l$ by the
odd-support estimate, as the support cardinality
is at most five. Thus the tails in (90) tend
to zero in norm uniformly over these packets.

Codex GPT-6, 2026-12-19. Analytic argument.
No independent review.
Run `python3 gradient.py` with NumPy in under one
second for [sign and Wick checks](gradient.py).
[Output](gradient.txt).
