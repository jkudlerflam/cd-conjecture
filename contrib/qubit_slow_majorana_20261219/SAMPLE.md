# Slow packet occupation at the ground-state scale

**[Proved.]** On the [nearest-neighbour qubit
line](README.md) let $p=|g|\to0$,
$\lambda=\log(1/p)$, $\gamma=p^2\lambda$ and
$h=\tau\gamma$ with $\tau$ in any fixed compact
interval, possibly varying. Use an invariant
thermodynamic ground state and the even Majorana
extension from [the response proof](RESPONSE.md).
Write $d=d_*(\tau)$ and $z=2d/\pi$ as in
[the scalar minimum](DETUNING.md). Both stay
bounded above and bounded away from zero.

On $N\in4\mathbb N$ sites with $N\sim\lambda^4$,
use the antiperiodic Majorana seam. There is a
two-outcome measurement **outside** the sample, of
probabilities tending uniformly to $1/2$, such that
in outcome $\sigma=\pm1$ the average excitation
densities relative to
$$
             \sum_j [ A_j+(\tau-\sigma z(-1)^j)B_j]
$$
are $O(1/\lambda)$ for the slow species and
$O(\sqrt{p+1/N}+1/N)$ for the active species.
In particular the slow estimate remains valid as
the gap in the reference goes to zero. At cancellation
this improves the $O(1/\sqrt\lambda)$ estimate in
[(31)](INTERVAL.md) for exact ground states.

## Measuring the sign

Take $M$ even of order $\lambda^{12}$, and put
$D_* = M^{-1}\sum_{j=M+1}^{2M}(-1)^j B_j$.
Use smooth measurement operators $F_\sigma=f_\sigma(D_*)$
as in (29), and linear approximations
$Q_\sigma=(I+\sigma D_*/d)/2$. In this proof $D_*$
always denotes this distant finite block.
By (13), translation invariance and the even length,
$$
 \begin{split}
 \langle F_\sigma^2\rangle&=1/2+O(1/\sqrt\lambda),\\
 \|(F_\sigma-Q_\sigma)\Omega\|
       +\|(D_*-\sigma d) Q_\sigma\Omega\|&\le C/\sqrt\lambda .
 \end{split}                                                     \tag{77}
$$
Indeed the functions in the second line vanish at
both $\pm d$ and have bounded Lipschitz constants.
For the first line one may replace $F_\sigma^2$
by $Q_\sigma$ the same way.

We also have, with $L_j$ as in (59),
$$
                  \|(L_0-D_*/\pi)\Omega\|
                                     \le C/\sqrt\lambda.         \tag{78}
$$
To see this let $\nu$ be the translation spectral
measure of $B_0\Omega$ on $0\le q<2\pi$, $v=|q-\pi|$,
and write $W(u)=\nu(v\le u)$. Equations (18) and
(37) give
$$
 W(u)\le w_*+C u^{4/9},\qquad
 \int_p^1|W(u)-w_*|\,du/u\le C,\qquad
 w_*=\pi(\tau\langle B_0\rangle-E(\tau)).
$$
For any fixed $b\ge3$ this implies
$W(\lambda^{-b})=w_*+O_b(1/\lambda)$ by monotonicity.
The multiplier of $D_*$ on $B_0\Omega$ is within
$C M v$ of one on $v\le\lambda^{-15}$ and bounded by
$C/(M v)$ on $v\ge\lambda^{-3}$. Between these radii
the total mass is $O(1/\lambda)$. Thus in squared
$L^2(\nu)$ norm it differs from the inner indicator
by $O(1/\lambda)$. The same is true of
$$
           \psi(v)=\lambda^{-1}\int_p^1
                          {\bf1}_{v\le u}\,du/u
$$
by Jensen, since differences of nested indicators
have squared norm equal to the absolute mass difference.

Finally the multiplier of $L_0$ is
$\psi(v)/\pi+O(1/\lambda)$ uniformly. In the integral
after (59), at $v\ge p$ one may extend time to infinity
with error $O(1)$ before division by $\lambda$.
Indeed for $q=\pi-v$ the interval in $k$ is
$[0,\pi-v]$. At $v\le1$ the sum of sines is bounded
below by a constant times $v$ plus distance to the
nearer endpoint, giving an integrated tail bounded
by $C\int_{1/p}^\infty e^{-c u v}\,du/u$. For $v>1$
the full integral is bounded. Reflection covers the
other half. The full integral is (40), obtained by
centering at $q/2$ and integrating $\sin^2 x/\cos x$.
It differs from $\pi^{-1}\log_+(1/v)$ by $O(1)$.
For $v<p$ compare with $v=p$ using the uniform
momentum Lipschitz bound after (59) at each time.
This proves (78).

As $\|[D_*,L_0]\|\le C/M$ by locality,
(77) and (78) imply
$$
             \|(L_0-\sigma d/\pi) Q_\sigma\Omega\|
                                     \le C/\sqrt\lambda.         \tag{79}
$$

## Comparing packet commutators

Let $P$ be the low generator projection used in (68).
The proof there applies for bounded $\tau$ since
$|h|/p$ stays bounded. Use the [derivative $D$ of
(74)](GAP.md#alternating-derivative), and a slow
one-particle packet $x(f)$ supported on $1,\ldots,N$
with complex coefficients and $\|f\|_2\le1$.
Write $D_a$ for the constant-sign derivative
$(D_a f)_j=2(f_{j+1}-f_{j-1})$. Extend by zero in
taking these two differences. Then with $Q=Q_\sigma$,
$$
 \begin{split}
 &\left\|\gamma^{-1}P[H,x(f)]Q\Omega
       - iP x((\tau D_a-\sigma z D)f)Q\Omega\right\|\\
 &\hspace{35mm}\le C\left(\lambda^{-1}
                              +\|D f\|_2/\sqrt\lambda\right).    \tag{80}
 \end{split}
$$

Use (68) with $Q$ as right factor. The detuning
term is exact. For the response combine neighbours
as in (74). The sum-difference error from
$L_j+L_{j-1}$ is $O(1/\lambda)$ as there, now with
$Q$ in place of the other factors. In commuting a
bond past $Q$, the extra weights are bounded by
$C/M$ and supported on $M+2$ starts, with bounded
Euclidean norm. In the derivative term one needs
a tighter bound than a direct sum of (70) because
$N$ is large.

Here are the details. For coefficients $a_j$ of norm
one supported on $0,\ldots,N+1$,
$$
 \left\|\sum_j a_j
        \{x_j Q,\,L_j-(-1)^j L_0\}\right\|
                     \le C\log(2+N)/\lambda .                   \tag{81}
$$
For any fixed displacement $l$, summing
$a_j\{x_j Q,B_{j-l}\}$ costs a bounded norm by the
odd-support and commuting argument just used.
The same bound holds for any partial sum and for
a common bond in place of $B_{j-l}$ by the CAR.
Use the integral representation before (59).
Up to time $N+1$, sum the absolute coefficient norm
$C/(1+u)$ with this bound. Above that time, telescope
the staggered difference from 0 to $j$. For the step
at $k$ the **same operator** occurs at all $j\ge k$,
with alternating sign. Its norm before integration
is at most $C/(1+u)^2$ by (70). Thus the cost of
all steps integrates to $O(1)$ before division by
$\lambda$. This proves (81). Replace the remaining
$L_0$ by its scalar on the sign using (79) and
$\|[L_0,x(f)]\|\le C/\lambda$ as in (74).
This proves (80).

## Positive energy and the remote measurement

Choose $X=x(f)$ to be any normalized annihilator of
the slow reference on the antiperiodic ring, of
positive excitation energy $e$. Use the Fourier
basis with two-site cells. Each $f_j=O(1/\sqrt N)$
uniformly. In the two folded momenta the symbols
of $iD_a$ and $iD$ anticommute, with squared values
$16\sin^2 k,16\cos^2 k$ respectively. Thus
$$
 e=4\sqrt{\tau^2\sin^2 k+z^2\cos^2 k},\qquad
 \|D f\|_2\le C(e+N^{-1/2}).
$$
Indeed the ring estimate is at most $e/z$ and
passing to zero extension costs $O(N^{-1/2})$ at
the ends. The commutator in the reference is
$-e X$ with the same boundary error on the line.
Consequently for $v=XQ\Omega$, (80) gives
$$
 \|P[H,X]Q\Omega/\gamma+ e P v\|
                        \le C(1/\lambda+e/\sqrt\lambda).        \tag{82}
$$

We need to pay for the derivative of $Q$, which
need not be small in the norm of an unprojected
commutator divided by $\gamma$. First,
$$
 \|G^{1/2}Q\Omega\|^2\le C\gamma/M,\qquad
 \|G^{1/2}v\|^2+\|G^{1/2}X^\dagger v\|^2
                                      \le C\gamma\sqrt N .      \tag{83}
$$
For the first use
$\langle Q G Q\rangle=\langle[Q,[H,Q]]\rangle/2$.
Only $O(M)$ triples of nearby bonds occur after
factoring $M^{-2}$, with detuning terms of size
$O(\gamma)$ and the same bound in expectation
for each $g(A_j+s)$ insertion by the single-entry
case of (68). Here $s=2/\pi$. For the other two
bounds expand $\langle Y^\dagger[H,Y]\rangle$ with
$Y=XQ,X^\dagger X Q$. Every differentiation of a
packet contributes total absolute coefficient
$O(\sqrt N)$, that of $Q$ contributes $O(1)$.
The other factors are uniformly bounded with
bounded $J$ commutators, so (68) applies again.

It follows that $\|(1-P)v\|^2\le C\gamma\sqrt N\lambda/p$.
Also $\|[G^{1/2},X^\dagger]\|\le C\sqrt p$.
In fact $\|[G,X^\dagger]\|\le Cp$ by the odd-packet
bound. In the integral for the positive square root,
the commutator with $\exp(-uG)$ is bounded by
$C\min(1,up)$ by integrating the semigroup derivative.
Integrating with weight $u^{-3/2}/(2\sqrt\pi)$ proves
the stated bound on the domain and its bounded extension.
Apply this to $(1-P)v$ and use (83) on the full vector to obtain
$$
 \|G^{1/2} X^\dagger P v\|
      \le C\sqrt\gamma\,N^{1/4}(1+\sqrt\lambda),\qquad
 |\langle P v,X G Q\Omega\rangle|/\gamma
      \le C N^{1/4}(1+\sqrt\lambda)/\sqrt M=O(\lambda^{-4}).
$$
In particular no bound on a spectral gap of the slow
sector has been used.

Take the inner product of (82) with $P v$ and use
$Gv=[H,X]Q\Omega+XGQ\Omega$. Positivity gives
$$
      e\|P v\|^2\le C(1/\lambda+e/\sqrt\lambda)\|P v\|
                                               + C\lambda^{-4}.
$$
For $e\ge1/\lambda$ this implies
$\|P v\|\le C(1/\sqrt\lambda+1/(\lambda e))$.
Add back the exponentially small discarded norm,
replace $Q$ by $F_\sigma$ via (77) and normalize.
With the trivial occupation bound also included,
$$
 \frac{\langle F_\sigma X^\dagger X F_\sigma\rangle}
      {\langle F_\sigma^2\rangle}
       \le \min\{1,C(\lambda^{-1}+(\lambda e)^{-2})\}.          \tag{84}
$$

At most $C(1+N y)$ energies are below $y$ by the
uniform positive lower bound on $z$. Summing (84)
in dyadic shells above $1/\lambda$ and separately
below it gives average occupation $O(1/\lambda)$.
This proves the slow assertion.

For the active part use the exact ground energy
estimate (12) and the norm of the perturbation.
The excess density of the unmeasured active modes
is $O(p+1/N)$ including the changed seam.
Averaging over outcomes leaves it unchanged because
the measurement is on disjoint sites and even.
Since each outcome has probability bounded below
and nonnegative excess, the free level count gives
the claimed active bound as in (31).

Codex GPT-6, 2026-12-19. Analytic proof.
No independent review.

## Longer physical intervals at cancellation

At $\tau=0$ the physical ground state now satisfies
$$
         S(\ell)=(1/3+o(1))\log\ell,\qquad
                 1\ll\ell\ll \log(1/|g|).                       \tag{85}
$$
Use each of the measured states on the $N$ sites,
averaged over even translations in the antiperiodic
Majorana convention. This preserves the excitation
counts. Their weighted mixture on the sampled
interval differs from the original even spin
marginal by $O(\ell/N)$ in trace norm. Indeed the
two measurement operators act outside the whole
$N$-site interval, so the unconditioned state there
is exactly unchanged. Every even translated sample
gives the original expectations unless it straddles
the seam. The error costs $o(1)$ in entropy.
Discarding physical odd expectations by parity
averaging costs at most $\log2$ as in (29).

Run [the restricted covariance argument](INTERVAL.md#entropy-on-growing-intervals)
with sample size $\ell$, auxiliary size $N$, and
excitation density $C/\lambda$. Its two vanishing
inputs are $\ell/N$ and $\ell/\lambda$. The two
half-circle seas give $1/3$ each in the doubled
sample as there. Halving and mixing the two signs
at entropy cost at most $\log2$ proves (85).

Run `python3 sample.py` with NumPy in under a
second. [Finite checks](sample.py) verify the folded
eigenvalues and derivative bound through 128 sites
and illustrate the dyadic sum for a unit prefactor.
[Output](sample.txt). They do not enter the analytic
estimates.
