# Integrable fluctuations in the common qubit response

**[Proved.]** Use the line, sample and sign vectors of
[(149)](RESOLVENT.md) and write
$\theta(\tau)=|\tau|\log(2+1/|\tau|)$ with value
zero at the origin. The derivative replacement
for any $\|a\|_2\le1$ supported in $|j|\le2N+2$
satisfies
$$
 \left\|\sum_j a_j\{x_j,L_j-(-1)^j L_0\}\psi_\sigma\right\|
                                                     \le C/\lambda .
                                                                    \tag{173}
$$
For the residual $C_f$ of (128), assume $\|f\|_2\le1$
supported within $N+2$ of zero. Let $Z$ be a bounded-length
product of slow linear packets in that interval with
bounded Euclidean norms, stride-two differences in the
$u$ gauge at most $C/\lambda$, and
$\|\mathscr D_\sigma Z\|\le C/\lambda$, allowing $I$.
Then for $1/\lambda\le b\le1$,
$$
 \|P_b Z C_f\psi_\sigma\|
       \le C\left(b+\lambda^{-1}+\sqrt{d_N}+
                                   \varepsilon_s+\theta(\tau)\right).
                                                                    \tag{174}
$$
These estimates retain the actual density and sign error.
In particular there is no extra logarithmic coefficient
on the inverse power of $\lambda$.

## Normalized kernels

At each time $u$ of [(59)](RESPONSE.md) put
$v=1+u$ and $k_r=v b_r(u)$. We have
$$
 \|k\|_1\le C,\quad \|k\|_\infty\le C/v,\quad
 \|k\|_2\le C/\sqrt v,\quad \sum k_r=0.
$$
The first two are from (59), the third follows,
and the last follows from the Fourier integral
there at momentum zero. Write $M_j=\sum k_r B_{j-r}$.
In the notation of [(171)](FLUCTUATIONS.md) we have
$$
              M_j-(-1)^jM_0=A_j(k)-(-1)^j A_0(k),
$$
since the uniform mean vanishes in the convolution
and the staggered mean cancels. For $u\le\lambda^{11}$
the tail outside $|r|\le\lambda^{25}$ has absolute
sum $O(v/\lambda^{25})$ by $|q_r|\le C/|r|$.
Use the exact cancellation first. Then (171)
applies up to this negligible error by (143) on the
tail of the quadratic and quartic commutators.
For the anticommutator insertion the same tail
bound follows by odd support at each fixed offset.

In particular the first line of (171) gives
$$
 \left\|\sum_j a_j\{x_j,M_j-(-1)^jM_0\}\psi_\sigma\right\|
                              \le C(v^{-1/2}+\lambda^{-1/8}).
$$
For the common term use (143) to move $A_0(k)$
to the right at cost $O(1/v)$, and apply (171)
on the incoming vector. Integrate against
$du/(\lambda v)$ up to $\lambda^{11}$. Above that
time the partial sums of the linear packet are
bounded. The telescoping argument in (96) with
(70) costs at most $C\lambda^9/v$ for the normalized
kernel. This proves (173).

## Applying the comparison to the primitive

Define
$$
 \begin{split}
 R_u(W)&=\sum_j\{[B_j,W],M_j-(-1)^jM_0\},\\
 \mathcal R(W)&=\sum_j\{[B_j,W],L_j\}-2(\delta W)L_0 .
 \end{split}
$$
They are related by integration of $R_u$ against
$du/(\lambda v)$ up to $1/p$, with the additional
commutator $[L_0,\delta W]$ of norm at most
$C\|W\|/\lambda$ by (143). Evenness of $k$ gives
$$
              R_u(W)=[Q(k),W]-\{\delta W,A_0(k)\}.
$$
Indeed expansion of the centred interaction gives
both orders of the product with the differentiated
bond. For $W=x(a)$ or $U_\eta(t)$ as in (171),
that result gives
$$
       \|R_u(W)\psi_\sigma\|\le C(v^{-1/2}+\lambda^{-1/8}),
                         \qquad u\le\lambda^{11}.              \tag{175}
$$
Again commute the common term to the right using
(143) with $\sup |k_r|\le C/v$. For either field
we have also $\|R_u(W)\|\le C\|W\|$ by (143)
and the absolute kernel sum. At $u>\lambda^{11}$
the telescoping argument above gives
$C\lambda^9\|W\|/v$ using (143) on the partial
staggered commutators. For the smooth projections
in the primitive use their truncations as in (146).

Take the primitive $J_\eta$ of [(162)](PRIMITIVE.md).
Its integrated linear part is one bounded linear
packet by the multiplier estimate there, so (175)
applies to it directly. For its cubic part use both
bounds at once. With $a=v^{-1/2}+\lambda^{-1/8}$,
$$
 \int_0^\lambda \|R_u(U_\eta(t))\psi_\sigma\|\,dt
       \le C\int_0^\infty\min(a,l/(1+t)^2)\,dt\le C'\sqrt{la}
$$
for $u\le\lambda^{11}$. This gains a positive
inverse power of $v$ while costing only $\sqrt l$
in offset. The large $u$ tail can be applied to
the already integrated primitive of norm
$O(1+\log l)$. Hence
$$
                \|\mathcal R(J_\eta)\psi_\sigma\|
                                      \le C\sqrt l/\lambda .   \tag{176}
$$

For the permitted linear packet words
$\|\mathcal R(Z)\|\le C/\lambda$ in **operator norm**.
For a single factor group the derivative as in
(100). The paired kernel has norm cost $O(1/\lambda)$
by (90), while the common replacement on the
derivative costs $O(\log(2+\lambda)/\lambda^2)$
by (96) and the stride bound. The commutator of
a common bond sum with a bounded-degree factor
costs $O(1/\lambda)$ by (143). For products use
the exact identity
$$
 \mathcal R(UV)=U\mathcal R(V)+\mathcal R(U)V
                                   +2(\delta U)[L_0,V],
$$
since the first term defining $\mathcal R$ is a
derivation by kernel symmetry. It follows that (176)
holds also with $ZJ_\eta$ in the argument.

Apply the [response before changing the kernel](BANDWIDTH.md#the-response-estimate)
to $ZJ_\eta$. Its error in slow units is bounded by
$C\|ZJ_\eta\|/\lambda$. The cost of the kernel change
on the incoming vector is now (176). The scalar
replacement costs $C(1+\log l)\varepsilon_s$ by (143).
As after (162), the two spectral cutoffs and the
derivative on $Z$ therefore bound each projected
pure part by $C\sqrt l\,(b+\lambda^{-1}+\varepsilon_s)$,
using $1+\log l\le C\sqrt l$.

In (146) the detuned contraction difference is at
most $C(\theta(\tau)+1/N)$ by summing
$\min(1,|\tau|/|\cos k|)$ directly. Below $|\tau|$
use the grid count, and above it sum on dyadic
shells, with $1/N$ as the minimum distance on
the grid. All other errors there are unchanged.
The result now follows from (90) since (150)
implies $\sum_{l\ge2}\sqrt l\,|r_l|<\infty$ and
the tail beyond $\lambda$ costs $O(1/\lambda)$.
This proves (174).

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
