# Full transfer and a large-price obstruction

**[Proved.]** In [the gate chain](GATE.md) raise $m_B$
from $9/2$ to $h+1/2$ with $h\ge4$, using the same
price prescription with the changed scalar paths.
For every $n$, at all but finitely many $h$ the
[interaction matrix in (18)](CLIFFORD.md#complete-return)
has rank **$n$** for every sufficiently small nonzero
$\xi$. This is a rank in the compatible Clifford directions,
so each channel contributes a Jordan-Wigner bilinear.

There is also an obstruction. For fixed even $n$, sufficiently
large $h$ and then sufficiently small nonzero $|\xi|$, the
quadratic chain obtained by **discarding the fields** has
a nonsingular active Bloch matrix at all real momenta.
For odd $n$ the only zeros of its determinant are the
simple forced ones at $0,\pi$. The fields are actually
present in the microscopic reduction. The obstruction
tests a proposed field cancellation on its own and
does not imply a gap of the full physical chain.

## Rank

The diagonal of each scalar leg is now $h+[j=n]$.
Increasing $h$ only improves all positive gap estimates.
In the spacing proof use the common shift range
$[h-2,h+3]$ and $(h+3)I-H$ in the heat comparison.
The lower bound on the sum of the bulk diagonal and
the shift is still six, so all increment estimates apply.

Write $B_{jk}=l_j\cdot r_k$, $1\le j,k\le n$.
This matrix is real analytic near $\xi=0$. Its entries
are rational in $h,\xi$ by tracing the finite two-leg
inverse against the corresponding normalized Clifford
products. Put $T=\lim_{\xi\to0}B/\xi^2$ and $p=n+1-j$,
$q=k-1$. The heat derivative formula gives
$$
 T_{jk}=(2h)^{-2(p+q)-3}
 \left[\frac{(2p+2q+2)!}{(2p+1)!(2q+1)!}
             +O_n(h^{-1})\right].                               \tag{19}
$$
Indeed remove the scalar exponential $e^{-ht}$ from a
heat entry between cuts at distance $p$. The first term
is $t^p/p!$ by the unique shortest path. Convolving
two such entries gives $e^{-ht}t^{2p+1}/(2p+1)!$ to
leading order. The right derivative has $q$ in place of
$p$. Integrate their product. Taylor remainders before
integration can be bounded by the next power of $t$
times a fixed exponential using the finite matrix
exponential series.

Let $C_{jk}$ denote the factorial ratio in (19), used only
in this note. For each $m=1,\ldots,n$, take its last
$m$ rows in reversed order and first $m$ columns.
Removing positive row and column factors gives the
moment matrix
$$
    \left[\int_0^\infty u^4 e^{-u} u^{2i}u^{2k}\,du
                      \right]_{0\le i,k<m},
$$
strictly positive definite by polynomial independence.
In (19) the powers of $2h$ separate into row and column
factors too. Hence all those square minors of $T$ are
nonzero for sufficiently large $h$. Rationality excludes
only finitely many prices from the full-rank conclusion.
Taking $\xi$ sufficiently small at any remaining price
proves the claim about $B$.

## Checking the whole unit circle

Use $z=e^{i\vartheta}$ and the bulk pencil
$zT-z^{-1}T^\mathsf{T}$. A nonzero scalar and reversal
of momentum do not matter here. With $t=1/(2h)$ set
$c=(n+1)/2$ and divide row and column $j$ each by
$t^{n+3/2-2|j-c|}$. For the $z$ term the remaining
power is
$$
 2(k-j+|j-c|+|k-c|)
$$
where $k$ in this formula denotes a column index.
It is zero exactly for $j\ge c\ge k$ and is otherwise
positive. Hence the limiting pencil is $zD-z^{-1}D^\mathsf{T}$
with $D_{jk}=C_{jk}[j\ge c\ge k]$. The Laurent coefficients
converge.

For $n=2m$ the only block of $D$ is the invertible
lower left $m$ by $m$ minor just proved. The limiting
determinant is its squared determinant, independent of
$z$. For $n=2m+1$ order the indices as left, centre, right.
Write the nonzero rectangle of $D$ in this order as
$$
 \begin{pmatrix} u^\mathsf T & d\\ A&v\end{pmatrix}.
$$
The outer $2m$ block of the pencil has determinant
$(\det A)^2$, while the scalar Schur complement is
$(z-z^{-1})(d-u^\mathsf T A^{-1}v)$. Both factors apart
from $z-z^{-1}$ are nonzero by the $m$ and $m+1$
minors, treating the empty determinant as one. The same
formula at $m=0$ simply reads $(z-z^{-1})d$.

For every odd-size pencil of this form the determinant
is divisible as a Laurent polynomial by $z-z^{-1}$
since the matrices at $1,-1$ are skew. After any such
division the Laurent coefficients still converge, so
the determinant or quotient stays bounded away from
zero on the entire unit circle for large enough $h$.
At fixed such $h$ the same compactness argument passes
from $T$ to $B/\xi^2$. This proves the asserted zero
count. It leaves the moderate-price problem open.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
