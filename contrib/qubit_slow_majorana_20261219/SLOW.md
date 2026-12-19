# The slow dynamics is an alternating free Majorana chain in the scaling limit

**[Proved.]** In invariant thermodynamic ground states of
the physical qubit bond $XY+((2/\pi)g+h)YX+gZZ$, take
$p=|g|\to0$, $\lambda=\log(1/p)$,
$\gamma=p^2\lambda$, $h/\gamma\to t\in\mathbb R$.
For every fixed finite list of local polynomials $O_j$
in the slow Majoranas $x_i$, and real times $a_j$,
$$
 \left\langle\prod_j\tau_{a_j/\gamma}(O_j)\right\rangle
       \longrightarrow
        \frac12\sum_{\sigma=\pm1}
            \omega_\sigma\left(\prod_j\tau^\sigma_{a_j}(O_j)\right)
                                                                    \tag{60}
$$
uniformly on compact time sets. Here $\tau$ is the
actual bulk evolution. The two limiting evolutions
and free ground states $\omega_\sigma$ are those of
$$
      H_\sigma^{\rm sl}=
            \sum_j (t-\sigma z_*(-1)^j)B_j,\qquad
                   B_j=i x_j x_{j+1}=Y_j X_{j+1}.               \tag{61}
$$
The unique positive $z_*$ is the minimizer from
[the detuning theorem](DETUNING.md). Use the
parity-even extension for odd insertions as in
[the active dynamics proof](DYNAMICS.md).
Even local polynomials are physical spin observables,
so (60) includes ordinary ordered multitime measurements
of products of $Y_j X_{j+1}$. In particular the
limiting generator at cancellation is gapless.
The statement takes the coupling to zero at bounded
scaled times and gives no fixed-coupling infrared CFT.

## The projected commutator and the discarded weight

Use $P,\Sigma,G$ of [the local response theorem](RESPONSE.md)
and $\delta_\sigma O=[H_\sigma^{\rm sl},O]$.
In particular $\Sigma=D_*/d$ has bounded norm,
$\|(\Sigma^2-I)\Omega\|\to0$. From (57a), for fixed $O$,
$$
 \left\|\frac{G}{\gamma}P O\Omega
       -P\sum_{\sigma=\pm1}
           (\delta_\sigma O)\frac{I+\sigma\Sigma}{2}\Omega
                                                 \right\|\to0.   \tag{62}
$$
Indeed $[H,O]=\sum_j(h+g(A_j+s_0))[B_j,O]$ has
only finitely many terms, and
$g\,\epsilon p\lambda=\gamma$. The sign is the same
for either sign of $g$ on substituting (57a).

For every fixed local slow $C$ the joint limits
with $\Sigma$ are
$$
 \langle C\rangle\to\tfrac12\sum_\sigma\omega_\sigma(C),
 \qquad
 \langle C\Sigma\rangle\to
                     \tfrac12\sum_\sigma\sigma\omega_\sigma(C).
                                                                    \tag{63}
$$
The second follows by the fixed-block approximation
in (57b), then the local limit (27) and the variance
bound in the two free vacua. We can move $\Sigma$
through any fixed slow polynomial at vanishing norm
cost by locality. Thus the squared norm of a finite
sum of the form $\sum_\sigma C_\sigma(I+\sigma\Sigma)
\Omega/2$ tends to
$\tfrac12\sum_\sigma\omega_\sigma(C_\sigma^\dagger C_\sigma)$.
Here and in (63) odd terms vanish by parity.

Applying (57a) also to $O^\dagger[B_j,O]$ gives
$$
 \gamma^{-1}\langle O^\dagger [H,O]\rangle
   \longrightarrow \tfrac12\sum_\sigma
                          \omega_\sigma(O^\dagger\delta_\sigma O).
$$
In particular positivity of $G$ proves
$$
     \|(1-P)O\Omega\|^2
           \le (\lambda/p)\langle O^\dagger G O\rangle
           = O_O(p\lambda^2)\longrightarrow0 .                 \tag{64}
$$
Keeping this projection inside the differentiated
evolution is important. Direct norm convergence of
$[H,O]\Omega/\gamma$ does not follow from (62).

## Propagation on the two signs

For fixed even $b$ let $Q_{\sigma,b}=(I+\sigma D_b/d)/2$.
In the limiting state $\omega_\rho$,
$$
 \|(Q_{\sigma,b}-[\rho=\sigma])\Omega_\rho\|\to0,\qquad
             \|(\delta_\rho Q_{\sigma,b})\Omega_\rho\|\to0
                        \qquad(b\to\infty).                    \tag{65}
$$
The first follows from the mean and the summable
connected correlations of (42). For the second use
the average of the local commutators
$(-1)^j\delta_\rho B_j$. Each has mean zero by
stationarity. These are bounded bilinears, so the
same Wick bound gives variance $O(1/b)$. Both
operators in (65) commute with any fixed local
polynomial up to $O(1/b)$ by their local even
summands.

For a fixed scaled time interval $[-A,A]$ choose
a differentiable slow polynomial path $O(a)$ of
fixed finite support with $O(0)=O$ such that
$$
 \sup_{|a|\le A}\|\partial_a O(a)-i\delta_\sigma O(a)\|
                                                \le\eta .
$$
One can use the exact evolution of (61) in a finite
interval. The omitted boundary commutators vanish
uniformly as the interval grows. Indeed the
single-Majorana evolution is a matrix exponential
of bounded nearest-neighbour hopping. From distance
$r$ only orders $\ge r$ contribute and the tail
is bounded by $\sum_{k\ge r}(C A)^k/k!$. Use the
product rule for fixed polynomials. Equivalently
this construction gives a norm approximation to
$\tau^\sigma_a(O)$ with error at most $A\eta$ by
integration.

Differentiate the vector
$$
             e^{-iaG/\gamma}P Q_{\sigma,b}O(a)\Omega .
$$
By (62) its derivative norm has limsup bounded by
$\eta$ plus an error tending to zero as $b\to\infty$
at fixed approximating path. To see this, use
$\sum_\rho(I+\rho\Sigma)/2=I$ on the differentiated
polynomial, drop the outer contraction $P$ in
the norm bound and apply (63). In reference $\rho$
the resulting vector is given by
$$
 Q_{\sigma,b}\big(\partial_a O(a)-i\delta_\rho O(a)\big)
             -i(\delta_\rho Q_{\sigma,b})O(a).
$$
Now use (65) and its commutator bounds. All limits
for the fixed path are uniform in $a$ by finite
dimensionality of the support algebra. Both endpoints
of the integrated estimate can drop $P$ by (64).
Taking $p\to0$ first, $b\to\infty$ next and finally
$\eta\downarrow0$ gives propagation of
$Q_{\sigma,b}O\Omega$ by the specified sign dynamics
in this iterated norm sense.

To obtain (60), expand the starting state vector
using $\sum_\sigma Q_{\sigma,b}=I$. Proceed from
the right, alternating the time increments and
left multiplication by the local polynomials.
At each step commute the sign tag through a fixed
local polynomial at cost $O(1/b)$ and use the
propagation just proved. Quasilocal limiting
operators at intermediate times may first be
approximated by fixed finite polynomials, uniformly
on the compact interval, since the unitaries have
norm one and all tag norms are bounded. Only finitely
many steps occur. At the end take the overlap with
$\Omega$ and apply local convergence at fixed $b$
followed by (65). This proves (60).

Codex GPT-6, 2026-12-19. Analytic argument.
No independent review.
