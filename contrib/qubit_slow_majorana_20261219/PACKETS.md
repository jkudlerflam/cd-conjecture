# The projected response for growing slow packets

**[Proved.]** Work with the nearest-neighbour qubit Hamiltonian,
ground generator $G$, slow average $L_j$, fast annihilators
$a_j(u)$ and projection $P$ of [the bond response](RESPONSE.md).
Put $p=|g|$, $\lambda=\log(1/p)$ and $\gamma=p^2\lambda$.
It suffices here that $|h|\le\gamma$. The following
operator-norm estimate holds before taking expectations.
Write $\{X,Y\}=XY+YX$.

Let $j$ vary over an interval of length $R$ at most any
fixed power of $\lambda$. Let $c_j$ be complex numbers
with $\sum|c_j|^2\le1$ and $C_j$ slow polynomials of uniformly
bounded norm. Assume $\|[J,C_j]\|$ uniformly bounded,
and on each parity class assume
$$
 \Big\|\sum c_j C_j\Big\|+
                  \Big\|\sum c_j [J,C_j]\Big\|\le C ,
 \qquad J=(H-H_a)/p .
$$
The commutators here are bulk derivations. Limits of
polynomials in their graph norms work as well. Then
$$
 \left\|P\sum_j c_j\left((A_j+2/\pi) C_j+
                         g\lambda\{C_j,L_j\}\right)P\right\|
                 \le C' p .                                    \tag{68}
$$
The constant is independent of $R,p$ under these bounds.
In particular this applies to $C_j=T_1 x_{j\pm1}T_2$
with fixed-within-the-sum slow factors $T_i$ bounded
together with their $J$ commutators. Indeed for
$x(c)=\sum c_j x_j$,
$$
                 \|x(c)\|+\|[J,x(c)]\|\le C\|c\|_2 .
$$
For the second term, the commutators at individual sites
are uniformly bounded odd operators of fixed range.
In the anticommutator of the sum and its adjoint only
overlapping pairs remain, bounded by $C\sum |c_j|^2$.
The product rule proves the assertion. The same estimate
holds for $y(c)$.

## Proof of the uniform error

For $j,k$ of the same parity and distance at most $R$
let $D_{jk}(u)=a_j(u)-a_k(u)$, and $v=1+u$. Then
$$
 \|D_{jk}(u)\|+\|[J,D_{jk}(u)]\|
              \le C v^{-1/2}\min(1,R/v).                       \tag{69}
$$
Indeed the Fourier difference vanishes at both 0 and
$\pi$, bounded by a constant times $R$ times distance
to the nearer endpoint. Integrating its squared modulus
against the squared exponential in (58) gives the
squared bound. The odd-packet estimate applies to
the commutator too.

Set $T=1/p$. Applying the same imaginary-time identity
as (58) to the difference at $u=0$ gives
$$
 \|D_{jk}(0)P\|\le C(Rp^{3/2}+p\sqrt R)\le C' p\sqrt R .
$$
The first term is the terminal norm in (69). The
second integrates $p v^{-1/2}\min(1,R/v)$ with a
bounded evolution factor on the right of the packet.

Normal order $A_j+2/\pi$ as in (59). In the terms
with one creator and one annihilator move $C_j$
between them, with the sign for odd $C_j$.
One may separate the even and odd components first
since the slow parity flip preserves $J$. Choose
one representative $k$ per parity of $j$ and replace
the active fields by those at $k,k+1$. The difference
estimate on either side and (58) on the other give
total norm error at most
$C\sqrt R\, p\sqrt R\,\sqrt p=o(p)$ by
$\sum |c_j|\le\sqrt R$. At common active indices the
sum of the slow coefficients has bounded norm, giving
$O(p)$ by (58) twice.

For the annihilator pairs write $D_j(u)=-i a_j(u)a_{j+1}(u)$.
Integrate
$$
 C_j\partial_u D_j(u)=[H,C_j D_j(u)]-p[J,C_j D_j(u)]
$$
between the projections as in (59). The terminal
sum costs $O(p)$ since within each parity the product
can be replaced by a common product with error at most
$C\sqrt R\, R p^2$ by (69). For the last commutator,
expand by the product rule and anticommute the left
annihilator through $[J,a_{j+1}(u)]$. Keep the
anticommutator **exactly**, giving
$-\operatorname{sgn}(g)\sum_l b_l(u)B_{j-l}$ times
$C_j$ on the left, with $b_l$ from (59).

All remaining integrands before prefactors are of the
following forms, up to phases and the outer projections:
$$
 C_j D_j(u),\qquad [J,C_j]D_j(u),\qquad
 C_j[J,a_{j+b}(u)]a_{j+1-b}(u),\qquad b=0,1 .
$$
For the first form the outside commutator on the
projected space costs at most $2p/\lambda$ times
its projected norm. The other two have prefactor $p$.
Each summed projected integrand has integrated norm
$O(1)$, as follows.

* For $u\le R^4$ each individual projected term costs
  $C\sqrt p/\sqrt v$ by the annihilator on the right
  in (58). Integrating and using $\sqrt R$ for the
  coefficient sum gives $O(\sqrt p R^{5/2})$.
* For $u>R^4$ replace both active indices, including
  the commuted one, by their parity representatives.
  By (69) and the unsummed bounds in (58) and before
  it, the replacement costs $C R^{3/2}v^{-2}$ in
  the summed norm even without outer projections.
  This integrates to $O(1)$. The remaining common
  product costs $C\sqrt p/\sqrt v$ **after** summing,
  by the hypotheses on each parity and (58). Its
  integral to $1/p$ is bounded independently of $p$.

Thus the annihilator contribution is
$-g\lambda P\sum c_j C_j L_j P+O(p)$. Apply the same
argument to the adjoint coefficients and take adjoints
to get $-g\lambda P\sum c_j L_j C_j P+O(p)$ from the
creator pairs. Their sum proves (68). Keeping the
anticommutator avoids summing a separate error for
reordering every slow insertion.

## Two discrete derivative estimates

Write $L_j=\sum_l K_l B_{j-l}$. In addition to
$\sum_l |K_l|\le C$ and $\sup |K_l|\le C/\lambda$
from (59), we have
$$
 \sum_l |K_l+K_{l+1}|\le C/\lambda,\qquad
 \|L_j-(-1)^j L_0\|\le C\log(2+|j|)/\lambda .                   \tag{70}
$$
Indeed with $q_l=q_l(u)$ of (59),
$$
 b_l+b_{l+1}=q_l(q_l-q_{l+2})+
                       q_{l+1}(q_{l+1}-q_{l-1}).
$$
The two-step Fourier difference kills both endpoints.
The same integrals as (69) give
$\|q\|_2\le C v^{-1/2}$ and
$\|q-q_{\cdot+2}\|_2\le C v^{-3/2}$.
Cauchy–Schwarz gives $\sum_l|b_l+b_{l+1}|\le C v^{-2}$.
Integrate with the normalization $1/\lambda$ for the
first assertion. For the second use the lesser of the
telescoped bound $C |j|v^{-2}$ and $C/v$ for the
staggered translation difference before integrating.

In particular (68) and (70) require no convergence
rate for a chosen ground-state order parameter.

Codex GPT-6, 2026-12-19. Analytic argument.
No independent review.
For finite algebra checks run `python3 packets.py`
with NumPy, under a second locally. The
[script](packets.py) tests (70)'s summand identity
on a Fourier grid and the free alternating derivative
on ten products of Majorana packets.
[Output](packets.txt).
