# Uniformity out to the two-term qubit model

**[Proved.]** Keep the notation of [the exchange window](DETUNING.md),
$H=XY+(sg+h)YX+gZZ$, $p=|g|$, $\lambda=\log(1/p)$,
$\gamma=p^2\lambda$, but allow $\tau=h/\gamma$ to vary
arbitrarily for $|h|\le1$. The energy estimate
$$
                  e(g,h)=-s+\gamma E(\tau)+O(p^2)                \tag{32}
$$
has an **absolute** error constant. For example, the
two-term qubit bond $XY+gZZ$ takes $h=-s g$ and has
$e=-s-s^2p+O(p^2)$. More generally $e=-s-s|h|+O(p^2)$
if $|\tau|\ge c\log\lambda$ for any fixed $c>2/\pi^2$.
These two terms for the two-monomial chain are independent
of the sign of $g$. Its only dimensionless coefficient
after fixing scale is $g$, with ratio $1/p$ at small $p$.

For any translation-invariant state within $O(p^2)$ in
energy density, the excitation density of the active
Majorana chain relative to its uniform vacuum obeys
$$
                     \langle N_y\rangle/L=O(p).                 \tag{33}
$$
Use restrictions to rings with the antiperiodic seams,
taking a limsup at $L\to\infty$ for each $p$. The constant
may depend on the energy tolerance throughout. If
$|\tau|\to\infty$ then, with $b=\langle B_j\rangle$,
$$
 |\tau|(s+\operatorname{sgn}(\tau)b)
             \le 2G(\tau/2)+O(1/\lambda),\qquad
               G(t)=-s|t|-E(t)\ge0.                             \tag{34}
$$
In particular for $XY+gZZ$ the slow uniform energy excess
is $O(p)$. Its physical entropy obeys
$$
      S(\ell)=(1/3+o(1))\log\ell,\qquad 1\ll\ell\ll p^{-1/2}.    \tag{35}
$$
As in (28) this applies to the actual spin state in a
simultaneous limit.

## Paying only for the needed uniform field

The product trial of (12) already gives the desired
upper bound with absolute error. Indeed
$|b_*|,|d_*|\le s$ and the field enters the trial
expectation exactly. The function $G$ is even, decreasing
on the positive half-line by $|E'|\le s$. As $t\to\infty$,
$$
                 G(t)\le C(1+t)e^{-\pi^2 t/2}.
$$
For instance write $v=z_*/t$, $r$ as before with
$\tau=t,z=z_*$. By stationarity and rationalizing $r-t\sin k$,
$$
 G(t)=\frac{s z_*^2}{2}\int_0^{\pi/2}
       \frac{\cos^2 k}{r}\frac{r-t\sin k}{r+t\sin k}\,dk
   =\frac{s z_*^2}{2t}\int_0^\infty
             \frac{e^{-2x}}{(1+v^2\sinh^2 x)^{3/2}}\,dx
$$
under $\tan k=v\sinh x$. This gives the bound by (19).

For large fields one can apply (18) at a smaller magnitude
which depends on the momentum radius. Put
$$
 t(u)=\log(2+\log(1/u)),\qquad
 \tau_u=\operatorname{sgn}(\tau)\min(|\tau|,t(u)).
$$
For the rest use $\operatorname{sgn}(\tau)b\ge-s$ by
the path norm. Thus, with $w_*=\pi(\tau b-E(\tau))$,
$$
 W(u)\le w_*+a(u),\qquad
 a(u)=C[(1+t(u))u^{4/9}+G(t(u))],\qquad
                  \int_0^1 a(u)\frac{du}{u}<\infty.             \tag{36}
$$
Indeed the loss in switching to $\tau_u$ is zero for
$|\tau|\le t(u)$, and otherwise at most
$G(t(u))-G(\tau)$ before multiplying by $\pi$.
This estimate is meant in the large-ring limit, with
the same vanishing seam errors as (18). In particular
$a(u)\to0$ at zero. Integration gives the lower bound
in (32) by (1) and (2). Keeping the extra $pN_y$ as
in (26) proves (33). Comparing at $\tau/2$ by using
the same trial for a near-minimizer proves (34).
Indeed its field energy changes by $-\tau\gamma b/2$,
and the result follows from (32) and $G\ge0$.

One further consequence for near-minimizers will be useful.
In the large-ring limit
$$
       \int_p^1|W(u)-w_*|\frac{du}u\le C,\qquad
       W(v)\ge w_*-\frac{C}{\log(v/p)}\quad(p<v\le1).            \tag{37}
$$
The first estimate follows from the two energy bounds
and (36), the second by monotonicity. Statements on
$W$ can equivalently be used with finite rings and
vanishing errors at each fixed $p$. In particular, for
fixed $K>1$ and small $p$, the mass between radii
$p\sqrt K$ and $\eta>p\sqrt K$ is at most
$a(\eta)+2C/\log K$, up to endpoint conventions using
the inner radius closed.

## Uniform reference and entropy

For $|\tau|\to\infty$ and fixed sign of $\tau$, both
species converge locally on their even algebras to
their uniform vacua, the slow one minimizing
$\operatorname{sgn}(\tau)\sum B_j$. For clarity, on
a long seamed ring average over Majorana translations
after the parity average used in (29). This recovers
the input even spin marginal to $O(\ell/L)$ by the
same argument, now without a sign measurement.
The active and slow free energy excesses at unit
coupling tend to zero by the interaction norm and
(34). Splitting their free modes at the square root
of the respective excess bounds the excitation densities
by quantities tending to zero, as in (31). The local
recursion and odd-string proof after (31) give full
spin convergence to this uniform product of Majorana
vacua. When $\tau$ changes sign use the corresponding
reference on each subsequence.

For $XY+gZZ$ the slow excess is $O(p+1/L)$ by (34)
and the path seam estimate, and the active one is
also $O(p+1/L)$ by the interaction norm. One may choose
$L\in4\mathbb N$ arbitrarily large at each $p$.
The two uniform species both have two scalar jumps
after doubling. With excitation density $O(\sqrt p)$
the [entropy argument of (28)](INTERVAL.md#entropy-on-growing-intervals)
now gives (35). The seam entropy error vanishes for
$\ell^2/L\to0$, and the parity average costs at most
$\log2$ as before.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
