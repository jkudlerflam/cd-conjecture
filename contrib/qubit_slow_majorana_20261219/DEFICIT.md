# Saturation of the integrated staggered structure bound

**[Proved.]** For the [physical qubit bond](SECOND.md) take
$p=|g|\to0$, $h\to0$, $\lambda=\log(1/p)$,
$\gamma=p^2\lambda$, $\tau=h/\gamma$. In any invariant
state within $o(p^2)$ of the unrestricted minimum in
energy density put
$$
 w_*=\pi(\tau\langle B_0\rangle-E(\tau)),\qquad
 W(u)=\nu(|q-\pi|\le u)
$$
for the translation structure measure of $B_0=Y_0 X_1$
as in [(78)](SAMPLE.md). Then
$$
             \int_p^1 (w_*-W(u))_+\,\frac{du}u=o(1).           \tag{104}
$$
For bounded $\tau$ this sharpens all the remote sign
vector errors in (77)–(79) from $O(1/\sqrt\lambda)$
to $o(1/\sqrt\lambda)$. The small error matters when
summing the resulting squared errors over a full
logarithmic number of sites.

## Keeping the high-momentum deficit

Pass to a subsequence with $\tau\to t$ in the extended
real line. Use the [sharp second coefficient](SECOND.md)
with fixed large cutoff $M$ and fixed small radius $\eta$.
As in that proof, restrictions to large rings give
$W$ at all continuity radii in the large-ring limit,
sufficient for the integrals. We can use continuity
radii for $\eta$ throughout a given sequence. Take
the large-ring limit before $p\to0$.

In the estimate just before (46), with $m=Mp$,
the integral for the comparison kernel is exactly
$$
      \int_{|q-\pi|\le\eta} Q\,d\nu
       = c_\eta W(\eta)+\frac1\pi\int_m^\eta W(u)\frac{du}u .
$$
Use $W\le w_*+a$ from (36) on the **positive** excess
only. Thus one can add
$$
                 \frac1\pi\int_m^\eta(w_*-W(u))_+
                                                    \,\frac{du}u
$$
to the expression inside the limsup on the left of
(45), retaining every other estimate. For fixed
$\eta$ the omitted part from $\eta$ to one is $o(1)$.
Indeed $w_*\to d^2$ by (43) and every open arc about
$\pi$ has limiting mass at least $d^2$ by (42).
This also holds for $t=\pm\infty$ with $d=0$.
One may therefore put one in place of $\eta$ in
the added term before sending $\eta\downarrow0$.
The upper error from $\int_0^\eta a(u)\,du/u$
still vanishes.

Insert the strengthened (45) and unchanged (46)
into (44). The comparison with the matching energy
(38) now gives
$$
 \lim_{M\to\infty}\limsup_{p\to0}
                    \int_{Mp}^1(w_*-W(u))_+\,\frac{du}u=0 .
$$
In detail, after division by $p^2$ the extra term
in the lower bound has positive sign. The difference
between the other terms and the attained coefficient
tends to zero with $M$ by the identity after (46)
and the $O(M^{-1/2}+1/\log M)$ error. Finally at
fixed $M$ the deficit integral from $p$ to $Mp$ is
bounded by $(\log M)(w_*-W(p))_+=o(1)$. For finite
$t$ this follows from [(48)](SCALE.md), and for
infinite $t$ from $w_*\to0$. This proves (104).

## Sharper sign control

From now on assume $\tau$ bounded. For each
$0<\alpha<1$, monotonicity and (104) give uniformly
$$
 W(v)\ge w_*-o(1/\lambda),\qquad p^\alpha\le v\le1.
$$
Indeed divide the integral by $\log(v/p)$.
By [(18)](DETUNING.md) the reverse estimate holds
with error $C v^{4/9}$. Thus for every fixed $b\ge3$
one has $W(\lambda^{-b})=w_*+o(1/\lambda)$.
For the staggered block $D_R$ of (13), uniformly for
$R\le p^{-\alpha}$,
$$
  c'\langle(|D_R|-d_*(\tau))^2\rangle
     \le \tau\langle B_0\rangle-\langle D_R^2\rangle/\pi
             -E(\tau)+C R^{-2/3}
     \le o(1/\lambda)+C R^{-2/3}.                              \tag{105}
$$
For the first inequality use (15), and for the
second use $W(p^\beta)$ as after (18) at
$\alpha<\beta<1$. A spatial shift changes at most
the sign of the block in this statement.
For the distant even block $D_*$ of length of order
$\lambda^{12}$, this proves the claimed sharpening
of (77) by the same Lipschitz comparison.

For (78) write $I_u={\bf1}_{|q-\pi|\le u}$ in
$L^2(\nu)$. The multiplier of $D_*$ differs from
$I_{\lambda^{-15}}$ in squared norm by $o(1/\lambda)$.
Indeed use the inner and outer bounds of (78),
and the improved difference of the masses at
$\lambda^{-3}$ and $\lambda^{-15}$. For the logarithmic
average $\lambda^{-1}\int_p^1 I_u\,du/u$, first
replace the integrand on $u\ge\lambda^{-3}$ by
$I_{\lambda^{-15}}$, at norm cost $O(\log\lambda/\lambda)$.
Over the rest, Jensen bounds the squared error by
$$
 \frac1\lambda\int_p^{\lambda^{-3}}
     |W(u)-W(\lambda^{-15})|\,\frac{du}u=o(1/\lambda)
$$
by (104), the $C u^{4/9}$ reverse error and the mass
estimate above. The multiplier approximation of (78)
has uniform error $O(1/\lambda)$. This proves
$$
 \|(L_0-D_*/\pi)\Omega\|+
 \max_\sigma\|(L_0-\sigma d_*(\tau)/\pi)Q_\sigma\Omega\|
                                        =o(1/\sqrt\lambda),     \tag{106}
$$
where the second term uses (77) and
$\|[L_0,D_*]\|\le C/\lambda^{12}$ as before.

Codex GPT-6, 2026-12-19. Analytic argument.
No independent review.
