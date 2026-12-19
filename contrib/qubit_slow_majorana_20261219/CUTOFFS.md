# Comparing energy cutoffs to control the sign and entropy

**[Proved.]** On the physical qubit line of
[(120)](PRECISION.md) take $p=|g|\to0$,
$\lambda=\log(1/p)$, $L=1+\log\lambda$,
$\gamma=p^2\lambda$, $h=\tau\gamma$ for $\tau$ in
any fixed compact set. Then
$$
 e(g,h)=-s+\gamma E(\tau)-p^2
       \{C_{\rm alt}(\tau)+C_{\rm fl}(\tau)\}
                              +O(p^2 L^2/\lambda).             \tag{153}
$$
In any translation-invariant thermodynamic ground
state all the sign vector errors in (121) are
$O(L/\lambda)$. With the measured sample of
[(149)](RESOLVENT.md) one has
$$
 d_N\le C L^2/\lambda^2,\qquad
 S(\ell)=\tfrac16\log\ell+
     \tfrac16\log(1+\min\{\ell,1/|\tau|\})+o(\log\ell),
 \qquad 1\ll\ell\ll\lambda^2/L^2.                              \tag{154}
$$
The entropy is for an interval of physical qubits,
with $1/0=\infty$. In particular the coefficient is
$1/3$ at cancellation in this joint limit. The
infrared charge at fixed parameters remains open.

## Regular part with an unknown density

Keep $N\sim\lambda^8$ and the distant measurement of
length of order $\lambda^{12}$. Put
$$
 t_N=\sqrt{d_N}+\lambda^{-1},\qquad B=L t_N .
$$
The preceding estimates already imply $B=o(1)$.
We will bound the sign errors in terms of $B$ and
then close using (149). Write $d=d_*(\tau)$ and
use $W,\nu,\nu^0,w_*$ as in (122). For $|r|\le\lambda^5$,
$$
 |\widehat\nu(r)-\widehat{\nu^0}(r)|
       +|\langle B_0\rangle-b_*(\tau)|\le C t_N .               \tag{155}
$$
As in (122), the four-field Wick error in each outcome
averaged over even translations costs $O(\sqrt{d_N})$.
The seam and grid errors are $O((1+|r|)/N)$. Average
also over the two possible origins of the test. The
unconditional target is translation invariant, and
the two signs of the free reference are translates
of each other. Thus the comparison after this last
average is independent of the outcome probabilities.
In particular $|w_*-d^2|\le Ct_N$ and $w_*$ stays
bounded away from zero.

Use the capped kernel $D^\eta$ of (123) with
$\eta=\lambda^{-3}$. Its Fourier coefficients at
$r\ne0$ obey
$$
             |\widehat D^\eta(r)|\le
                        C\min(1/|r|,1/(\eta r^2)).
$$
For the first bound integrate by parts once in
$v=|q-\pi|$. On $[\eta,\pi]$ the derivative equals
$-1/(\pi v)$ plus a uniformly integrable function
by (40), including the removable endpoint at $\pi$.
The integrals of $\sin(rv)/v$ on subintervals are
uniformly bounded by rescaling and one integration
by parts above unit argument. The second bound
is the variation estimate of (123). Use (155) up
to $\lambda^5$ and the absolute tail beyond, of
size $O(\lambda^{-2})$. As the free connected
density is bounded, we obtain
$$
     \int D^\eta\,d\nu=D_0(\pi-\eta)w_*+C_{\rm fl}(\tau)+O(B).  \tag{156}
$$
Here capping the connected contribution costs $O(\eta)$,
the uniform atom contributes zero and replacing $d^2$
by $w_*$ in the staggered contribution costs $O(B)$.

## Reusing the deficit at a lower cutoff

For a large fixed $x_0$ and $x_0\le x\le\lambda/8$
take the **energy proof** cutoff $M_x=e^x$,
$m_x=pM_x$. It is unrelated to the sign block length.
Define
$$
 I(x)=\int_{m_x}^{\eta} (w_*-W(u))_+\,\frac{du}u .
$$
We claim the following lower bound and recurrence,
uniform in $x$:
$$
 \begin{split}
 \frac{e(g,h)+s-\gamma E(\tau)}{p^2}
       + C_{\rm alt}(\tau)+C_{\rm fl}(\tau)
    &\ge I(x)/\pi-C\left(B+e^{-x/2}+I(x/4)/x\right),\\
 I(x)&\le C'\left(B+e^{-x/2}+I(x/4)/x\right).
 \end{split}                                                    \tag{157}
$$
Define the integral also at $x/4$ by the same formula.
The second inequality follows from the first by the
[trial estimate](TRIAL.md). The key to the first
is to avoid a fixed $1/\log M_x$ error in (124).

In detail, repeat [(124)](PRECISION.md#high-modes-with-a-moving-cutoff)
with $M_x,m_x$ and the present $\eta$ in the large-ring
limit at each $p$. Restoring the high denominators
costs $O(e^{-x/2})$, and $m_x/\eta$ is exponentially
small in $\lambda$. At $v\le p\sqrt{M_x}$ the
comparison with $Q(v)$ from (45) costs
$O(e^{-x/2}+m_x^2(1+\lambda))$. On
$p\sqrt{M_x}<v\le\eta$ the pointwise upper error
is $O(1)$, but its mass is at most
$$
 W(\eta)-W(p e^{x/2})\le
             C\eta^{4/9}+\frac4x I(x/4).                      \tag{158}
$$
Indeed (18) bounds the upper excess, and monotonicity
bounds the deficit at the smaller radius by averaging
over $[p e^{x/4},p e^{x/2}]$. The same estimate bounds
$|W(\eta)-w_*|$. The coefficient
$c_\eta-D_0(\pi-\eta)$ multiplying this last error
is bounded. For the logarithmic part of $Q$ use
$$
      \int_{m_x}^{\eta}W(u)\,\frac{du}u
      \le w_*\log(\eta/m_x)-I(x)+C\eta^{4/9}
$$
again by (18). Together with (156) this gives
(124) with $I(x)$ and error
$O(B+e^{-x/2}+I(x/4)/x)$.

In the low square use $\rho=\sqrt{w_*}$ as in
[the cancellation step](PRECISION.md#low-square-and-cancellation).
The error estimates there remain uniform. In fact
$pM_x^2$, $m_x(1+x)$, $(m_x^{4/9}+m_x^2)(1+x)$
and $p^2(M_x^4+M_x^3)$ are exponentially small in
$\lambda$ by $x\le\lambda/8$. The high normal and
commutator errors in (44) cost $O(e^{-x/2}+p(1+\lambda))$
in the current units. The cancellation of the two
integrals leaves the finite coefficient at $\rho$
up to $O(e^{-2x})$. Replacing $\rho$ by $d$ there
costs $O(t_N)$ by (155). This proves (157).

## From the recurrence to the sign

By (37), $I(x)=O(1)$ down to $x=0$. For each fixed
integer $k\ge0$, (157) now gives
$$
             I(x)\le C_k(B+(1+x)^{-k}),
                     \qquad 0\le x\le\lambda/8.                \tag{159}
$$
Induct on $k$ by inserting the preceding bound at
$x/4$ and using the trivial bound on the fixed
initial interval. In particular the energy remainder
is $O(p^2 B)$ by (157) at $x=\lambda/8$ and (119).

For $0\le y\le\log(\eta/p)$, average the deficit
on the interval from $p e^{y/8}$ to $p e^y$. Its
integral is at most $I(y/8)$. Use (159) with $k=3$
and the trivial bound for $y\le1$. Thus
$$
       (w_*-W(p e^y))_+
            \le C\left(\frac B{1+y}+(1+y)^{-4}\right).        \tag{160}
$$
For $u\ge\eta$ use the same estimate at $\eta$ by
monotonicity. In particular the deficit at each fixed
power $p^\alpha$ with $0<\alpha<1$ is $O_\alpha(B/\lambda)$.
Equation [(105)](DEFICIT.md) gives
$\langle(|D_*|-d)^2\rangle=O(B/\lambda)$ on the
remote block. This bounds the squared errors of (77)
involving $F_\sigma,Q_\sigma$ and $D_*-\sigma d$.

To bound $L_0$, the masses at $\lambda^{-16}$ and
$\lambda^{-6}$ are both $w_*+O(B/\lambda)$ by (160)
and the $C u^{4/9}$ upper excess. As in (78), the
multiplier of $D_*$ differs from the inner indicator
in squared norm by $O(B/\lambda)$, using the length
of order $\lambda^{12}$. The norm difference between
the logarithmic indicator average and that inner
indicator is at most
$$
 \begin{aligned}
 \frac1\lambda\int_p^1
     |W(u)-W(\lambda^{-16})|^{1/2}\,\frac{du}u
 &\le C\sqrt{B/\lambda}+\frac C\lambda
       \int_0^\lambda\left(\sqrt{\frac B{1+y}}+
                         (1+y)^{-2}+e^{2(y-\lambda)/9}\right)dy\\
 &\le C'\sqrt{B/\lambda}.
 \end{aligned}
$$
The upper excess in (18) gives the last exponential,
enlarging the constant away from zero. Use the uniform
$O(1/\lambda)$ multiplier error of (78) and commute
the block past $L_0$ as in (79). Including the incoming
spectral tail, we conclude that
$\varepsilon_s^2\le C B/\lambda$.

Finally [(149)](RESOLVENT.md) gives
$$
       d_N\le C\left(L\sqrt{d_N}/\lambda+L^2/\lambda^2\right).
$$
Absorb half the left side to get (154)'s density
bound. Thus $B=O(L^2/\lambda)$, which proves (153)
and the asserted sign estimates. The same entropy
transfer as after (152) proves the interval claim.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
