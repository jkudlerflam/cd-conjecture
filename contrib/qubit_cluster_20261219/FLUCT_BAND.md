# A nonzero pressure correction at the resonant qubit edge

**[Proved.]** In [the trial notation](FLUCT_TRIAL.md)
suppose either $p=0$, $w\le0$, or $p>0$, $Q'(p)=w$
and $Q''(p)\ge0$. Set $m=m_p$, $A=pQ''(p)$ so that
$m,A\ge0$. Define
$$
 \begin{aligned}
 x&=h q^2+m,\qquad E(q)=\sqrt{x(x+2A)},\\
 F(m,A,t)&=\int_0^\infty\left[
    \frac{x+A-E(q)}2-t\log(1-e^{-E(q)/t})\right]\frac{dq}{\pi}.
 \end{aligned}                                                  \tag{FB1}
$$
At $t=0$ drop the logarithm. For bounded parameters,
$$
 \frac B{\lambda^3}\Pi_u(z,\tau)
   \ \ge\ wp-Q(p)+F(m,A,t)/Z-o(1/Z).                            \tag{FB2}
$$
Thus the upper error order in [SQ1](ROOT_PRESSURE.md)
is sharp throughout the strictly occupied regime even at
**zero** temperature, and at fixed positive temperature in
each of its four regimes. On the attractive coexistence
line the occupied branch gives a strictly larger trial
correction than the vacuum branch for every finite $t$.
Comparing lower bounds alone does not determine the phase.

## Optimizing the finite-mode trial

For mode $j$ of (FT1) put $q=j\pi/R$. In position and
momentum variables $U=(b_j+b_j^\dagger)/\sqrt2$,
$V=(b_j-b_j^\dagger)/(i\sqrt2)$ the mode energy is
$$
           \tfrac12 [x V^2+(x+2A)U^2-(x+A)] .
$$
Rescale $U$ by $((x+2A)/x)^{1/4}$ and $V$ inversely.
The new oscillator has spacing $E(q)$ and ground energy
$(E(q)-x-A)/2$. The geometric sum gives precisely the
integrand of (FB1) as its total pressure. This supremum
is attained in the limit of the permitted trials. At
positive temperature first retain a finite initial part
of the Gibbs distribution in the new eigenbasis and
normalize, with converging entropy and energy. At zero
temperature take the ground vector. Each retained
eigenvector has finite old mean occupation since $x>0$.
Project the finite ensemble onto old counts through $M$
and renormalize. Its vectors converge in the form norm
by convergence of the weighted count sums and equivalence
of the two oscillator form norms after a fixed shift.
Its entropy converges by continuity of the finite Gram
matrix. Parity of every vector is preserved so first
moments vanish. Take products over the finitely many modes.

Now take $k\to\infty$ and then $R\to\infty$ after the dilute
limit. The summand is nonnegative and decreasing in $q$:
$x+A-\sqrt{x(x+2A)}=A^2/(x+A+E)$ for $q>0$.
It is $O(1+|\log q|)$ near zero and $O(q^{-2})$ at infinity,
uniformly on bounded parameter sets. Right endpoint sums
therefore converge to the integral. These estimates also
give continuity in all three parameters. For varying bounded
parameters pass to a convergent subsequence and use any
fixed finite trial for the limiting parameters, then
optimize. This proves (FB2).

For the occupied branch the zero-temperature value is
$$
                 F(0,A,0)=\frac{(2A)^{3/2}}{6\pi\sqrt h} .
$$
Indeed a primitive of $y^2+A-y\sqrt{y^2+2A}$ is
$y^3/3+Ay-(y^2+2A)^{3/2}/3$. In the strictly occupied
regime $A$ is bounded away from zero. To see sharpness
near the first-order transition use the maximizing branch
on each side. At positive temperature even the vacuum
branch gives a strictly positive thermal integral. Use
bounded parameters and $t$ bounded away from zero for
uniform strictness.

## Comparison right at coexistence

Take $\beta<0$, $v=b^2\beta^2/C_3$, $w=-v$. The two
maximizers are $0$ and $p_0=-b\beta/C_3$. Their respective
pairs $(m,A)$ are $(v,0)$ and $(0,2v)$. In fact
$$
                    F(0,2v,t)>F(v,0,t) .                        \tag{FB3}
$$
For $t=0$ this follows from the explicit value. For $t>0$
write $y=\sqrt h q$, $E_1=y\sqrt{y^2+4v}$, $E_0=y^2+v$.
The difference of integrands is
$$
       v/2-t\log\frac{\sinh(E_1/(2t))}{\sinh(E_0/(2t))}.
$$
The integral of $\log(E_1/E_0)$ vanishes since
$\int_0^\infty\log(1+a^2/y^2)\,dy=\pi a$ for $a\ge0$
by integration by parts. Subtract that logarithm from
the log ratio. The residual with multiplier $t$ is
$G(E_1)-G(E_0)$ with
$G(e)=t\log(\sinh(e/(2t))/(e/(2t)))$. For $e>0$,
$0<G'(e)<1/2$ by the bounds on $\coth u-1/u$, immediate
from $\tanh u<u$ and $e^{2u}>1+2u$. Since $E_1-E_0<v$,
the remaining integrand is strictly positive. This proves
(FB3).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
