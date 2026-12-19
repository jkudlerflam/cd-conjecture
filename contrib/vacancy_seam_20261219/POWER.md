# A power rate for a specified contact and arbitrary distant conditions

**[Proved.]** Use either the absolute spectral window of
[(11)](WINDOW.md) or the prescribed-array spectral window
of [(34)](ARRAY.md), with their respective hypotheses.
In both cases we can enlarge its width in hopping units
to $s^{3/4}$ (and any fixed multiple). In the prescribed
case $d(s)=o(\sqrt s)$ as in (30). For some $\xi>0$
the [conditional estimate](CONDITIONAL.md) improves to
$$
 \left|\langle(A_j-\alpha)B\rangle\right|
       \le C D^{-\xi},\qquad D=\min(R,1/s),                    \tag{44}
$$
for every internal contraction allowed to depend diagonally
on **all** gaps at distance at least $R$ from $j$,
$2\le R\le N/4$. Internal-only tests may take $D=1/s$
for sufficiently large $L$. The statement concerns any
unit vector in the indicated window at the specified
count. The exponent in this proof can be very small.

More generally, in the notation of the
[cut proof](../vacancy_rate_20261218/RATES.md), a neutral
physical word $F$ of fixed degree in fields with unit-bounded
packet norms, supported on $|x|\le\lfloor D/100\rfloor$
relative to the cut and with weighted norms
$\|f\|_{1/4}\le D^{1/2000}$, satisfies
$$
     \phi_j(F)=2\omega(F)\langle B\rangle+O(D^{-\xi}).           \tag{45}
$$
The exponent may depend on the degree. The control $B$
is kept fixed in all rank differences. The improvement
over arbitrary inverse logarithmic powers comes from
using an order proportional to the number of transfer
pairs and normalizing **before** iterating the recursion.

## Uniform estimates at growing difference order

Enlarging the window only changes the exponential
growth allowance in the moving-window proof by
$O(s^{3/4})$, absorbed at $\delta\gtrsim s^{1/20}$.
The gap recursion still absorbs the extra diagonal
term. Thus the single-field estimate (3) of the cut
proof and steps 1–2 with the smaller chart in
[CONDITIONAL](CONDITIONAL.md#a-smaller-chart) are
unchanged. In particular there are $k\asymp\log D$
transfer pairs and a projection $Q$ prescribing the
corresponding $4k$ filled and empty modes, with
$$
 \|1-Q\|_i\le C k^C D^{-1/1000}
$$
at every needed cut rank. Here $\|\cdot\|_i$ is the
rank-summed seminorm. Set
$X=k^{-1}\sum a^*(l_i)a(r_i)$,
$QXQ=cQ$, $Y=X-c$. We have $|c|\ge c_0>0$ and
$\|X\|\le1$.

On inputs with at most $d$ deviations from $Q$,
$$
       \|Y\|,\ \|Y^*\|
          \le C\left(d/k+\sqrt{(d+2)/k}\right).               \tag{46}
$$
Indeed the one-body matrix of $X$ has operator norm
$1/k$ as well as Hilbert–Schmidt norm $1/\sqrt k$.
After normal ordering, the number-preserving part
costs at most $C d/k$. For a two-creator term
$\sum_i a_i^* a^*(f_i)$ in deviation coordinates the
matrix element from a unit $d$-particle vector $\psi$
to a unit $(d+2)$-particle vector $\chi$ is bounded by
$$
  \Big(\sum_i\|a_i\chi\|^2\Big)^{1/2}
  \Big(\sum_i\|a^*(f_i)\psi\|^2\Big)^{1/2}
             \le \sqrt{d+2}\Big(\sum_i\|f_i\|^2\Big)^{1/2}.
$$
The last sum of squares is $O(1/k)$ by the block
Hilbert–Schmidt bound. Take adjoints for the reverse
term and use orthogonality of distinct input numbers
for each fixed number change. This proves (46).

Let $1\le p\le k$ and $F_0$ be any such word of degree
at most a fixed $d_0$, with $d_0\ge 4$. Allow an
additional factor $X^a$, $0\le a\le 2p$, on its left.
For $0\le r\le p$ the analogue of (6) of the cut proof is
$$
 \|Y^r X^a F_0\|_i
   \le C\sqrt{k}\,(C\sqrt{p/k})^r+C^p k^C D^{-1/1000}.          \tag{47}
$$
The same estimate holds with adjoint powers. Insert
$Q$ on the right. There are at most $d_0+2a+2r$
deviations at every intermediate stage. Apply (46),
using the fact that $p/k\le1$, and pay the square
root of the full bandwidth $O(k)$ just once. For
the remaining $1-Q$ term use $\|Y\|\le2$ and the
bandwidth estimate (2) of the cut proof. Constants
in this paragraph may depend on $d_0$.

With $\Delta u_i=u_i-u_{i+1}$ it follows that
$$
 \sup_i|\Delta^p\phi_i(F_0)|
 \le k^C\big[(C\sqrt{p/k})^p+C^p D^{-1/1000}\big] .            \tag{48}
$$
Indeed the iterated commutator (7) of the cut proof
has total binomial weight $2^p$ and the two sides
of the middle projection carry altogether $p$ factors
of $Y$ or its adjoint. The same estimate holds with
the additional $X^a$ above. As in the conditional
proof the contraction can be put next to the middle
projection since every complete word here is neutral
and within the smaller chart. To remove $X^p$, the
polynomial identity
$1=z^p T(z)+(z-c)^p U(z)$ has both polynomials of
degree at most $p-1$ and coefficient sums at most
$C^p$. Expand $z^{-p}$ through degree $p-1$ around
$c$ for $T$, using $\binom{p+j-1}j\le 4^p$ there.
For $U$ expand $1-z^p T(z)$ around $c$, drop the
first $p$ vanishing coefficients, and translate back.
Each translation costs only an exponential in $p$.
For the second term use (47) directly and pay $2^p$
for the outer difference. This proves (48) for
$F_0$ itself. The rank ranges needed are $O(k)$.

## Closing the recursion in one step

Define $u_i(F)=\phi_i(F)-2\omega(F)\langle B\rangle$.
The Wick recursion in step 4 of the cut proof, **stopped
at the first differences**, gives
$$
 u_i(F)=\omega(F)u_i(1)+\sum_a c_a\,\Delta u_{i+t_a}(F_a)
                          +O(C D^{-1/1000}).                   \tag{49}
$$
Here the degree does not increase, the coefficient
sum and shifts are bounded by constants depending
only on $d_0$, and the packet norms remain at most
one. To recall why, split the first field into its
annihilation and creation parts for the free sea.
Move the annihilation part to the right, keeping the
contractions. The creator moved through the rank
test gives a first difference for its left restriction.
Continue **only on shorter contractions**, so a bounded
number of these operations gives the scalar Wick term
and the first differences. With the control inserted,
the two endpoint estimates are just those in
[the conditional proof](CONDITIONAL.md#inserting-the-condition).
Projection onto the Fermi intervals, left restriction
and chart truncation increase weighted norms by a
fixed factor per step at most. The cut estimate used
on each endpoint requires only the larger bound
$D^{1/1000}$. Scalar contractions against a packet
already supported in the chart are unchanged by
truncating the projected packet back to it.

Now $u_i(n_0)=0$ exactly and $\omega(n_0)=1/2$.
Apply (49) to $n_0$ to eliminate $u_i(1)$ in (49)
**at each step**. The resulting formula expresses
$u_i(F)$ entirely by shifted first differences and
the same error. Its coefficient sum is bounded by
a fixed constant, with rank-independent coefficients.
Iterating $p$ times therefore costs only $C^p$, also
on the errors since each difference has norm at most
two on bounded sequences. All rank shifts together
are $O(p)$. At depth $p$ each packet has weighted norm
at most $C^p D^{1/2000}$.

Choose $p=\lfloor a k\rfloor$ for a sufficiently small
fixed $a>0$. Then all weighted norms fit $D^{1/1000}$,
all shifted rows and the remote condition fit the
chart, and (48) multiplied by the iteration cost is
at most
$$
           k^C\big[(C\sqrt a)^p+C^p D^{-1/1000}\big]
                  \le C' D^{-\xi}
$$
for some $\xi>0$. This uses both $k\le C_1\log D$
and $k\ge c_1\log D$ for large $D$. It proves (45).
Take $F=n_0 n_1$ for (44).

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
