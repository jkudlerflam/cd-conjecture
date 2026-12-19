# Removing packet separation in the cubic estimate

**[Proved.]** Use the [qubit ground representation](CUBIC.md)
and $p=|g|\to0$, $\lambda=\log(1/p)$, $\gamma=p^2\lambda$.
Allow $h=o(\gamma)$ and any positive $\eta\to0$. Write
$$
 P_b={\bf1}_{[0,\eta\gamma]}(G),\qquad
 X(b)=\sum_j b_j u_j,\quad
 Y_l(c)=\sum_j c_j Y_{j,l},\qquad
              u_j=(-1)^{j(j-1)/2}x_j .
$$
All coefficient sequences below have bounded Euclidean
norm, can be complex, and are supported in $|j|\le N$
with $N\le\lambda^5$. This leaves the sign block
$D_*$ of [(77)](SAMPLE.md) far outside the sample.
Call a sequence slow if
$\|b_{\cdot+2}-b\|_2\to0$. For products $Z_1,Z_2$ of
a bounded number of $X(b)$ with slow coefficients, and
$T=I$ or $D_*$, we have for every fixed $l\ge2$
$$
              \|P_b Z_1 Y_l(c) Z_2 T\Omega\|\to0 .              \tag{94}
$$
Require $c$ slow when $Z_2$ is nonempty. All packets
can overlap, including equal supports.

## Longer sums on the left

First extend [(92)](CUBIC.md) to this $P_b$, detuning
and support. Here the factors of $W$ are sums $F$
of translates of arbitrary fixed local odd slow-species
polynomials with bounded Euclidean coefficient norms.
No stride condition is needed for this step. In the
$u$ coordinates let $\delta=[\sum i u_j u_{j+1},\,\cdot\,]$.
We show
$$
                  \|P_b(\delta W) T\Omega\|\to0 .               \tag{95}
$$
The following details replace the absolute sums that
would grow too quickly in the proof of (92).

* Each $F$ is bounded together with its $J$ commutator
  by the odd-support estimate of [(68)](PACKETS.md).
  The sequence of norms $\|[B_k,F]\|$ has bounded
  Euclidean norm by finite overlap. This last bound
  holds also for $D_*$ and $L_0$ by their bounded
  absolute coefficient sums. Moreover
  $\|[L_0,F]\|\le C/\lambda$. For each translated
  summand only finitely many relative bond offsets
  enter this commutator. At each offset the new
  weights have Euclidean norm $O(1/\lambda)$ by (70),
  multiplying translates of another odd polynomial.
* When the commutator differentiates one such $F$,
  its bond entries with the other factors are finite
  sums of $a_j T_1 U_j T_2$ with $\|a\|_2\le C$ and
  $U_j$ translates of a fixed odd polynomial. Finite
  periods of coefficients from the gauge can be
  absorbed into $a$. These entries satisfy (68),
  including the parity restrictions, by the same
  estimate and product rule. Thus the cost of using
  the response after dividing by $\gamma$ is
  $O(1/\lambda)$.
* In these terms one has the extension of [(81)](SAMPLE.md)
  $$
     \left\|\sum_j a_j\{T_1 U_j T_2,L_j-(-1)^j L_0\}\right\|
                              \le C\log(2+N)/\lambda .          \tag{96}
  $$
  Indeed with $B_{j-r}$ in the second slot the sum
  has bounded norm uniformly in $r$, also for any
  partial sum. Move the bond next to $U_j$ using
  Cauchy–Schwarz and the first bullet. The resulting
  odd support has bounded cardinality, hence bounded
  overlap count, independent of $r$. A common bond
  is even simpler since the sum in the first slot
  is bounded. Integrate these bounds for the kernel
  up to time $N+O(1)$ using its absolute sum
  $O((1+u)^{-1})$. Above that time telescope from
  zero to $j$ separately on each half-line. Each
  step involves a common bond sum times a partial
  sum with staggered signs. Its norm is
  $O((1+u)^{-2})$ before the kernel normalization
  by (70), so all $O(N+1)$ steps integrate to $O(1)$.

Now expand $P_b G W T L_0\Omega/\gamma$, of norm
$O(\eta)$. The detuning costs $O(|h|/\gamma)$ by the
same odd sums and the bounded averages. Use the three
estimates above for the derivatives of $W$ and move
the remaining $L_0$ to the right. Differentiating
either average costs $O(1/\lambda+1/M)$ in the
response by the neighbouring-pair argument of (92).
We obtain $-2P_b(\delta W)T L_0^2\Omega+o(1)$.
Since $h/\gamma\to0$, (77)–(79) imply
$L_0^2\Omega=(s/\pi)^2\Omega+o(1)$ as there, proving
(95).

With $Z_2=I$ apply (95) to
$Z_1\alpha_t(Y_l(c))$ with the finite offset
truncations of [(93)](CUBIC.md#free-time-averaging).
Differentiating $Z_1$ costs $o(1)$ by the stride
condition. After averaging one can drop $P_b$ and
$Z_1$ from the norm at bounded cost and pass the
remote $T$ to the left for each truncation. The
equal-time anticommutator and both free-vacuum
bounds there apply unchanged, since they used
only local convergence and Euclidean coefficient
bounds. Split $c$ into real and imaginary parts.
This proves (94) with all extra packets on the left.

## Moving the remaining factors

Commute $Y_l(c)$ to the right one packet at a time
using the graded sign. Each extra term contains
$$
 \{Y_l(c),X(b)\}=\sum_{j,a} c_j b_{j+a}\{Y_{j,l},u_{j+a}\}.
$$
Only finitely many offsets $a$ contribute. Replace
$b_{j+a}$ by $b_{j+r}$ with $r=a\bmod 2$ at $o(1)$
norm cost by the stride bound and Cauchy–Schwarz.
Write
$$
 V_{j,r}=\sum_{a\equiv r\ (2)}\{Y_{j,l},u_{j+a}\},
 \qquad w_j=c_j b_{j+r}.
$$
The weighted sum of these even local operators has
bounded absolute weight. It passes through each
remaining packet with $o(1)$ norm error because
$\sup_j|b'_j|=o(1)$ for any slow sequence $b'$.
Indeed telescope squared moduli in steps of two and
use Cauchy–Schwarz. It commutes with the distant
$T$. It suffices to prove
$$
                     \left\|\sum_j w_j V_{j,r}\Omega\right\|\to0 .
$$

In both limiting vacua the mean of $V_{j,r}$ is
zero. In fact the [one-particle expression](CUBIC.md#both-free-states)
for $Y_{j,l}$ is a real linear combination of
$u_{j+a}$ in opposite-offset pairs with opposite
coefficients. Taking the expected anticommutator
with $u_{j+a}$ gives twice that real coefficient,
since only the one-particle part contributes and
the real part of the covariance is the identity.
Each pair has equal offset parity.

For fixed $H_0$ replace $V_{j,r}$ by its average
at $j,j+2,\ldots,j+2(H_0-1)$. The error in the
weighted sum is at most
$C_l H_0\|w_{\cdot+2}-w\|_1=o(1)$ by both stride
bounds. The squared norm of each average on
$\Omega$ converges uniformly in $j$ to its value in
the limiting mixture by (27), (43) and translation
invariance with the periodic gauge. This value is
$O_l(1/H_0)$. Wick expansion of the connected
correlation of two even local polynomials in either
vacuum has at least two cross contractions, each
$O_l(1/(1+|j-k|))$ for separated supports by the
half-circle Fourier integral. Sum the resulting
summable bound. The triangle inequality with
$\sum|w_j|\le C$, followed by $H_0\to\infty$,
proves the required vanishing and finishes (94).

Codex GPT-6, 2026-12-19. Analytic argument.
No independent review.
