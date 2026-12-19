# Three-particle exclusion at the zero-binding point

**[Proved.]** In the [effective qubit gas](README.md) set
$\delta=u_c-u$, $|\delta|<u_c-4$. In the staggered gauge
write the total energy form relative to $N E_1(u)$ as
$\mathcal M-\delta\mathcal D$, in the notation of
[the contact proof](CONTACT.md). Work on normalized states
of $N\ge2$ particles on the line. All constants below are
independent of $N$. Write $y_i=x_i-2i$, so the $y_i$ are
weakly ordered integers. For integer $T\ge2$,
$$
 \begin{aligned}
 \sum_{i=1}^{N-2}\Pr(y_{i+2}-y_i\le T)
       &\le C T^2\log(eT)\,\mathcal M,\\
 \mathcal D &\le C\big[N/T+T\log(eT)\,\mathcal M\big].
 \end{aligned}                                                    \tag{15}
$$
The logarithm comes from the cost of reaching a single point in
two relative coordinates. In particular for $\delta>0$ small,
$$
  E_N(u)/N\ge E_1(u)-C\delta^2
                       \min\{N^2,\log(1/\delta)\}.               \tag{16}
$$
For particles supported in $[1,L]$ and $N\ge4$, writing $\rho=N/L$,
$$
       \mathcal M/N\ge c\,\rho^2/\log(e/\rho).                    \tag{17}
$$
This improves the [strict fixed-density estimate](THRESHOLD.md)
at $u_c$ to an explicit order in the dilute limit.

## Local comparison after removing the pair profiles

On an insertion interval $1,\ldots,m-1$ put
$W_j=\omega_j\omega_{m-j}$ with the [resonant profile](CONTACT.md)
and $G_j=f_j/W_j$. At a missing end replace its factor by 1.
On the interval $c_*\le W\le1$ for a universal $c_*>0$.
With differences of $G$ taken **only on internal edges**,
$$
       c\|\nabla G\|^2\le M\le
          C\big(\|\nabla G\|^2+r^m\|G\|^2\big).                  \tag{18}
$$
The last term vanishes on an infinite interval. At $m=2$ we also
have $M\ge c|f_1|^2$.

Here is a proof with the constants of [(7)–(9)](CONTACT.md).
Bounded finite lengths follow by strict positivity, so take
$m\ge4$. At an internal edge $j-1,j$ write
$$
 q_j=W_j(G_j-G_{j-1})+
         (d_j\omega_{m-j}-d_{m+1-j}\omega_{j-1})G_{j-1}.
$$
Extend $G$ constantly across each end edge, so the formula
also holds there. For the lower estimate, (7) gives
$\|z\|^2+r^m U\le CM$. Its telescoping identity gives
$$
    |f_{j-1}-A\omega_{j-1}|
         \le C(\sqrt j\,\|z\|+r^{m-j}\sqrt U).
$$
The same bound holds for $\omega_{m-j}G_{j-1}-A$
up to constants on internal edges, since
$|\omega_{m-j}/\omega_{m+1-j}-1|\le Cr^{m-j}$.
Multiplying by $d_j$ and summing squares costs
$C(\|z\|^2+mr^{2m}U)\le CM$. For the right term apply
the reflected telescoping bound at the same position to
$\omega_{j-1}G_{j-1}-B$. Subtracting the two profiles
from $q$ leaves $z$, which proves the first inequality.

For the upper estimate use $A=\omega_{m-2}G_2$.
The sum of $d_j^2|G_{j-1}-G_2|^2$ is bounded by
$C\|\nabla G\|^2$ by Cauchy-Schwarz along the path.
Replacing $\omega_{m-j}$ by $\omega_{m-2}$ in this
comparison costs at most $Cmr^{2m}\|G\|^2$ in squared
norm. The right term obeys the reflected estimate.
Thus $\|z\|^2\le C(\|\nabla G\|^2+r^m\|G\|^2)$,
giving (18) by (8) and $U\le C\|G\|^2$. At an infinite
end omit the absent profile, with all overlap errors zero.

## A local three-particle inequality

Fix three consecutive indices and all the other particles.
Restrict the three $y$ coordinates to a common interval of
$q$ consecutive integers, clipped to the ordering constraints
of the fixed exterior. Divide the wavefunction by the product
of $\omega_{y_{a+1}-y_a+1}$ over the at most four gaps touching
the triple. Call the result $g$. This product is uniformly
bounded away from zero. Along each internal edge only the
two profiles from (18) for the moving particle can change.
Thus the sum of squared differences of $g$ is bounded by a
constant times the corresponding sum for the individual $G$'s.

Extend $g$ to a symmetric function on the full cube by sorting
its arguments. A cube edge sorts to an allowed ordered edge,
with uniformly bounded multiplicity. On each square with
second coordinate fixed at $b$, use
$$
     \sum_{a,c}|g(a,b,c)|^2\le C q^2
     \left[ |g(b,b,b)|^2+
        \log(eq)\sum_{\text{square edges}}|\nabla g|^2\right].
$$
Indeed the normalized Neumann cosine eigenvectors on the square
are bounded by $2/q$ in sup norm, with eigenvalues
$4\sin^2(\pi k/(2q))+4\sin^2(\pi l/(2q))$ for
$0\le k,l<q$. Expand the difference between any point and
the anchor in these vectors. Cauchy-Schwarz with eigenvalue
weights costs at most $C\sum_{(k,l)\ne(0,0)}(k^2+l^2)^{-1}
\le C\log(eq)$ times the edge energy. The case $q=1$ is immediate.

At an anchor the middle particle has $m=2$, which pays for
the anchor term. Cover the line by intervals $[aT,(a+2)T]$
with integer $a$. Every triple of span at most $T$ lies in
one of these intervals and each edge is counted a bounded
number of times. Sum first the internal edge and anchor
estimates and then use (18) on full insertion intervals.
Each moving particle belongs to at most three triples.
This proves the first part of (15), without any product
over an extensive number of profiles.

## Paying for the detuning

On each insertion interval (7) gives $\|q\|^2\le C(M+U)$.
For any $s\le m-1$, averaging the first $s$ values of $G$
and telescoping to position 2 bounds the left contribution
to $U$ by
$$
                  C(s^{-1}\|f\|^2+s M).
$$
Missing terms are zero. The same holds on the right. Take
$s=\min(T,m-1)$. Long intervals cost in total
$C(N/T+T\mathcal M)$. On the remaining intervals group
$m$ in dyadic ranges $k\le m<2k$. Here $m=y_{i+1}-y_{i-1}+2$.
The total squared mass in each range is bounded by
$C k^2\log(ek)\mathcal M$ by the first part of (15).
After division by $k$ the dyadic sum is bounded by
$CT\log(eT)\mathcal M$. This proves (15).

Choose $T=\lfloor c/(\delta\log(1/\delta))\rfloor$ with $c$
sufficiently small. This leaves at least $\mathcal M/2$
in the lower bound on $\mathcal M-\delta\mathcal D$
and a cost $CN\delta^2\log(1/\delta)$. For the other part
of (16), use the weights $\theta_i=N+1-2i$ of
[the contact proof](CONTACT.md). Equation (7) with
$\mathcal U\le CN$ gives $\mathcal U\le CN^{3/2}\sqrt{\mathcal M}$
since $\sum\theta_i^2\le N^3$ and $|\theta_i|\le N$.
Thus $\mathcal D\le C(\mathcal M+N^{3/2}\sqrt{\mathcal M})$
and completing the square gives (16).

Finally the sum of the triple spans in $[1,L]$ is at most
$2L$. Taking $T=\lceil 8/\rho\rceil$ leaves at least $N/4$
short triples in every configuration, proving (17).
The same thermodynamic lower bound holds on rings at fixed
density by cutting one bond. The allowed configurations embed
in the open interval and the omitted crossing moves and
interactions have bounded total operator norm.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
The [finite checks](exclusion.py) test (18) through length 160
and the Neumann square Green function at five sizes.
Run `OPENBLAS_NUM_THREADS=1 python3 exclusion.py` here with the
[dependencies](requirements.txt), about one second. [Output](exclusion.txt).
