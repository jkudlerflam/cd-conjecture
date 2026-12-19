# The slow density in terms of the sign error alone

**[Proved.]** Use the hypotheses and notation of the
[separated cubic bound](BALANCED.md), in particular
$N\sim\lambda^8$, $M\sim\lambda^{12}$, with detuning
$\tau$ in any fixed compact interval. Write
$L=1+\log\lambda$. In the measured slow species,
$$
                 d_N\le C(\varepsilon_s^2+L^2/\lambda^2).      \tag{149}
$$
Thus already $d_N=O(L^2/\lambda^{3/2})$ by (121).
In particular the [two-term entropy formula](CLOSED.md)
holds on $1\ll\ell\ll\lambda^{3/2}/L^2$.
Below we leave the dependence on $\varepsilon_s$
explicit for use in the energy estimate.

## The paired tail

For $r_l$ of [(88)](GRADIENT.md) we have
$$
       \sum_{l>R}|r_l|\le C/R,\qquad
             \sum_{2\le l\le R} l|r_l|\le C\log(2+R).         \tag{150}
$$
In the formula (59) the Fourier coefficients $q_l(u)$
are $O(1/|l|)$ uniformly in time by bounded variation.
Also $q_l-q_{l+2}=O(1/l^2)$ for $l\ne0$. Indeed
integrate twice by parts on $[0,\pi]$ with the
extra factor $1-e^{2ik}$. It vanishes at both
endpoints, where its derivative times the exponential
is bounded. The second derivative has integral of
absolute value bounded by a constant times
$$
          \int_0^\pi (1+u+u^2\sin k)e^{-4u\sin k}\,dk
                                \le C .
$$
Use symmetry and the linear lower bound on the
sine on the first half for the inequality. Thus
the identity after [(70)](PACKETS.md) gives
$|b_l+b_{l-1}|\le C/l^3$ for $l\ge3$. Up to
time $R$ the summed tail costs $O(R/R^2)$.
Above $R$ integrate the full $C/(1+u)^2$ bound
from that same identity. This proves the first
claim, and dyadic summation proves the second.

## Projected resolvent

Take a normalized reference annihilator $X=x(f)$
of energy $e>0$ on the ring as in (84). Put
$C_f=\sum_j f_{j-1}\{x_j,R_j\}$ as in (128).
By [(145)](BALANCED.md), (90) and (150) we have,
for $1/\lambda\le b\le1$,
$$
 \|P_b C_f\psi_\sigma\|\le C(b+q+eL),\qquad
       q=L^2/\lambda+\sqrt{d_N}+\varepsilon_s.                  \tag{151}
$$
Use the larger interval of support in (145), the
operator norm bound on the tail beyond $\lambda$,
and $|\tau|\le C e$ by the dispersion on this
compact set.

We first bound
$\|(G/\gamma+e)^{-1}P C_f\psi_\sigma\|$.
Above $G/\gamma=1$ the inverse is bounded and so
is $C_f$. For $e\le1$ take the first interval
$[0,b_0]$ with $b_0=\max(e,1/\lambda)$.
Its contribution is at most $C(L+q/e)$ by (151).
Above this interval take dyadic shells up to one,
shortening the last shell if needed. Each with
lower endpoint $a$ costs at most
$C(1+(q+eL)/a)$. There are $O(L)$ shells, and
the reciprocal endpoints sum to $O(1/b_0)$. For
$e>1$ the trivial bound suffices throughout. Thus
$$
          \|(G/\gamma+e)^{-1}P C_f\psi_\sigma\|
                                        \le C(L+q/e).          \tag{152}
$$

Return to the proof of [(128)](LONGER.md). With
the present $N$ the ring boundary error is only
$O(\lambda^{-4})$, and all accumulation factors
multiplying positive powers of $p$ are still
polynomial in $\lambda$. The support in the
common response replacement (96) can be extended
to $2N$ by the same split at kernel time $2N+1$,
at cost $O(L/\lambda)$ on a normalized derivative.
The commutator of the incoming sign costs
$O(\lambda^{-2})$ in slow units by the incoming
spectral cutoff. Keeping the residual as a vector
in that proof gives
$$
 \left\|(G/\gamma+e)P X\psi_\sigma
             -(2i/\lambda)P C_f\psi_\sigma\right\|
         \le C\left((L/\lambda+\varepsilon_s)e+\lambda^{-2}\right).
$$
Here $\|Df\|_2\le C(e+\lambda^{-4})$ is used on the
derivative packet. The tail outside $P$ is
$O(\lambda^{-5})$ in norm by (83) and the incoming
approximation, as there. Apply the inverse and (152),
replace $\psi_\sigma$ by $F_\sigma\Omega$ and
normalize. The occupation is bounded by
$$
 \min\left(1,C\left[(L/\lambda+\varepsilon_s)^2+
                                     (q/(\lambda e))^2\right]\right).
$$
At most $C(1+Ny)$ modes have $e\le y$. As in
[(133)](CLOSED.md), the mean of $\min(1,x^2/e^2)$
is $O(x+1/N)$. Consequently
$$
         d_N\le C(L^2/\lambda^2+\varepsilon_s^2+
                                 (\sqrt{d_N}+\varepsilon_s)/\lambda).
$$
Absorb half of $d_N$ by the elementary quadratic
inequality. This proves (149). Finally the active
error is $O(\lambda^{-4})$ by the estimate following
(84). The [entropy transfer](ENDPOINT.md#transfer-to-physical-entropy)
works whenever $\ell d_N=o(1)$, $\ell/\lambda^4=o(1)$
and $\ell^2/N=o(1)$, proving the stated application.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
