# A narrow energy and momentum window for the staggered qubit bond

**[Proved.]** In the [uniform qubit chain](README.md) put
$p=|g|\to0$, $\lambda=\log(1/p)$, $\gamma=p^2\lambda$,
and keep $\tau=h/\gamma$ in a fixed compact interval.
In any translation-invariant thermodynamic ground state
let $\mu$ be the joint energy and momentum measure of
$B_0\Omega=Y_0 X_1\Omega$, with energy measured from zero
and $v$ the circular distance from momentum $\pi$.
Let $d=d_*(\tau)>0$ as in [(14)](DETUNING.md). For each
$\delta>0$ there is a fixed $K=K(\delta)$ such that
$$
 \mu\left(v\le Kp/\lambda,\quad
           0\le E\le Kp^3/\lambda^2\right)
                   \ge d^2-\delta                               \tag{192}
$$
for all sufficiently small $p$. The weight on this rectangle
is at most $d^2+o(1)$ by [(182)](MOMENT.md) and (189).

The window includes static weight. If the ground vector
is unique in the even cyclic space, the positive even
spin gap is $O(p^3/\lambda^2)$ throughout this regime.
More generally, along sequences where that gap divided
by $p^3/\lambda^2$ diverges, (192) holds with $E=0$.
The unconditional [positive gap bound](SQUARED_LOG.md)
allows exact degeneracy. The argument below does not
decide which alternative holds at fixed coupling.

## Suppressing the energy of a sign measurement

Write $n$ for an even integer of order $\lambda^6$,
$D=D_n(x)$ for the [staggered block](BEYOND.md), and
$q=1/\lambda$. Choose $a>0$ with $4a<\inf d$ and a
smooth real odd function $f$ with $|f|\le1$ and
$f(t)=1$ on $t\ge a$. Write $F_x=f(D)$. By (189),
$$
  \|{\bf1}_{|D|\le 3a}\Omega\|\le Cq,\qquad
                    \|(D-d F_x)\Omega\|\le Cq.                  \tag{193}
$$
We will prove for the positive spin generator $G$
$$
            \langle F_x G F_x\rangle\le C\gamma q^2/n.          \tag{194}
$$
The two powers of $q$ come from testing on a block
whose magnitude is atypically small. A bound merely
using the size of the double commutator would lose both.

Work in the [Majorana extension](RESPONSE.md), where
$H=H_a+pJ$, $H_a=\sum A_j$, $A_j=X_jY_{j+1}$,
$J=\sum_j[\operatorname{sgn}(g)(A_j+2/\pi)+h/p]B_j$.
All $A_j$ commute with the slow algebra used in $F_x$.
Take a smooth real $R=R(D)$ equal to one on $[-2a,2a]$
and zero outside $[-3a,3a]$. For each $j$ let
$$
          C=n^2[F_x,[B_j,F_x]] .
$$
Uniformly in $x,j$ one has
$$
 \begin{split}
   \|C\|+\|[J,C]\|+\|[J,R]\|&\le C_0,\\
   \|C-RCR\|+\|[J,C-RCR]\|&\le C_0/n^2,\\
       \|C\Omega\|+\|[J,C]\Omega\|&\le C_0 q.                   \tag{195}
 \end{split}
$$

Here are details justifying the use of smooth functions
of growing blocks. For fixed $k\ge1$ the operators
$n^k\operatorname{ad}_D^k B_j$ have bounded norm and
range near $j$ by locality. Their commutators with $J$
are bounded too, and $\|[J,D]\|\le C_0$. A smooth
function $b(t,u)$ on a neighbourhood of $[-1,1]^2$
acting on the left and right copies of $D$ sends $T$
to $\sum_{t,u} b(t,u)P_t T P_u$ for the spectral
projections of $D$. This map is uniformly bounded
also in the norm $\|T\|+\|[J,T]\|$. Indeed extend
with a smooth cutoff and integrate the two Fourier
exponentials, using $\|[J,e^{izD}]\|\le C_0|z|$.
Apply this to $n^2\operatorname{ad}_D^2 B_j$ with
multiplier $-(f(t)-f(u))^2/(t-u)^2$. For $C-RCR$ the
additional factor $1-R(t)R(u)$ makes the numerator
zero in a full strip around the diagonal. We can use
four commutators instead, dividing by $(t-u)^4$,
which proves the first two lines.

Also $\|[J,R]\Omega\|\le C_0q$. For precision choose
the support of $R$ strictly inside $(-3a,3a)$ and
a second smooth cutoff $R_1$ supported in that
interval and one near the support of $R$. Then
$[J,R]\,(1-R_1)$ is $O(1/n)$ in norm. Indeed in
$[J,R]=\sum_l[\operatorname{sgn}(g)(A_l+2/\pi)+h/p]
[B_l,R]$ each of the $O(n)$ nonzero summands has
a separated multiplier and costs $O(n^{-2})$ by
the same construction. Use (193) for $R_1\Omega$.
Expanding $[J,RCR]$ now proves the last line of (195).

## The response with two small factors

We need
$$
                 |\langle(A_j+2/\pi)C\rangle|\le C_0 p q .     \tag{196}
$$
Use the active annihilators $a_j(u)$ of
[(58)](RESPONSE.md) and put $T=q/p$, $w=1+u$.
Besides $\|a_j(u)\Omega\|\le C_0\sqrt p$ we have
$$
                   \|a_j(0)R\Omega\|\le C_0\sqrt{pq}.
$$
Differentiate $e^{-uG}a_j(u)R\Omega$ as in (58).
The terminal norm at $T$ is at most $C_0 q/\sqrt T$
by (193), and the derivative costs at most
$C_0p/\sqrt w$ by (195). This proves the bound.
In the normal-ordered expansion of $A_j+2/\pi$,
terms with one creator and one annihilator therefore
cost $O(pq)$ by inserting $RCR$ between them.
The remainder costs $O(p/n^2)$ by (58).

Write $Z(u)=-i a_j(u)a_{j+1}(u)$. By stationarity,
$$
  \langle C Z(0)\rangle=\langle C Z(T)\rangle
              +p\int_0^T\langle[J,C Z(u)]\rangle\,du .
$$
At the endpoint use $\|R\Omega\|\le C_0q$ on both
sides of $C$ after localization, and $\|Z(T)\|\le C_0/T$.
The cost is $O((q^2+n^{-2})/T)=O(pq)$.
The integral with $[J,C]$ costs at most
$C_0p q\int_0^T\sqrt{p/w}\,du=O(pq)$ by (195) and (58).

For the other integrand,
$$
   \|[J,Z(u)]\|+ n\|[R,[J,Z(u)]]\|\le C_0/w.
$$
Indeed each $[J,a_j(u)]$ is a sum of bounded local
odd operators with coefficient vector of norm
$O(w^{-1/2})$. Commuting with $nD$ preserves that
estimate by bounded overlap, using the disjoint
odd anticommutator bound of [(68)](PACKETS.md).
The product rule and Fourier representation of $R$
give the display. Thus replacing $C$ by $RCR$ and
commuting the right $R$ to the vector gives
$|\langle C[J,Z(u)]\rangle|\le C_0(q^2+n^{-1})/w$.
Its integral with prefactor $p$ is $O(pq)$.
Taking adjoints handles the creator pair, proving (196).

Finally $|\langle C\rangle|\le C_0 q^2$ by (195)
and (193). In
$2\langle F_x G F_x\rangle=\langle[F_x,[H,F_x]]\rangle$
there are $O(n)$ contributions, each bounded by
$C_0(p^2q+|h|q^2)/n^2$. This proves (194).

## Recovering the physical spectral weight

Let $U$ implement one translation, commuting with $G$,
and average $F_x=(-1)^x U^x F_0 U^{-x}$ over $0\le x<L$,
writing $\Phi$ for this average applied to $\Omega$.
The commutator $[F_x,[H,F_y]]$ vanishes for
$|x-y|>n+2$. In the summed double commutator, each
other expectation equals $2\operatorname{Re}
\langle F_x\Omega,G F_y\Omega\rangle$, bounded by
(194) and positivity. Hence
$$
       \langle\Phi,G\Phi\rangle\le C_0\gamma q^2/L,\qquad
       \|\Phi\|^2\ge1-C_0(q+pLq).
$$
The latter follows from (191), (193) and the
mean of squared pair differences. Choose
$L=\lfloor c\lambda/p\rfloor$ for a sufficiently
small constant $c>0$. Above energy $Kp^3/\lambda^2$
the squared norm of $\Phi$ is at most $C_0/(cK)$.
Outside $v\le Kp/\lambda$ its squared norm is at
most $C_0/(cK)^2$ by the geometric sum multiplier.
First decrease $c$, then increase $K$.

By (193), $d\Phi$ differs by $O(q)$ in norm from
the averaged $D_n(x)\Omega$. The latter is obtained
from $B_0\Omega$ by two momentum multipliers bounded
by one. They commute with the joint projection, so
the same lower bound on projected weight passes to
the physical bond, giving (192). In the unique case
the kernel of $G$ has only momentum zero,
outside this window. This proves the stated corollaries.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
