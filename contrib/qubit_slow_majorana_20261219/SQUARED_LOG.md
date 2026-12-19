# Qubit intervals and slow packets up to the square of the logarithm

**[Proved.]** On one physical qubit per site take
$$
 H=\sum_j[X_jY_{j+1}+((2/\pi)g+h)Y_jX_{j+1}+gZ_jZ_{j+1}],
 \quad p=|g|\to0,\quad\lambda=\log(1/p),\quad\gamma=p^2\lambda .
$$
In any translation-invariant thermodynamic ground
representation the positive spin gap satisfies,
uniformly for real $h$,
$$
               \Delta_{\rm spin}\le C(p^2/\lambda+|h|).        \tag{177}
$$
For $\tau=h/\gamma$ varying in any fixed compact
interval the energy density and physical interval
entropy obey
$$
 \begin{split}
 e(g,h)&=-2/\pi+\gamma E(\tau)
       -p^2\{C_{\rm alt}(\tau)+C_{\rm fl}(\tau)\}+O(p^2/\lambda),\\
 S(\ell)&=\tfrac16\log\ell+
         \tfrac16\log(1+\min\{\ell,1/|\tau|\})+o(\log\ell),
                       \qquad 1\ll\ell\ll\lambda^2 .
 \end{split}                                                    \tag{178}
$$
Here $1/0=\infty$, with coefficients from
[(14)](DETUNING.md) and [(39)](SECOND.md). At
cancellation the entropy coefficient is $1/3$.
The continuum multi-time and even spectral limits
[(101)–(103)](CONTINUUM.md) hold throughout
$$
                1\ll R\ll\lambda^2,\qquad hR/\gamma\to m.       \tag{179}
$$
These are joint weak-coupling limits. They leave
open the infrared behaviour at each fixed $g$.

## Occupations without a logarithmic factor

Use $d_N,\varepsilon_s$ of (145) on the same ring
of $N\sim\lambda^8$ sites. We show
$$
                    d_N+\varepsilon_s^2\le C/\lambda^2.       \tag{180}
$$
Let $q=\lambda^{-1}+\sqrt{d_N}+\varepsilon_s$ and
take a normalized reference annihilator $X=x(f)$
of energy $e>0$. Repeat the vector calculation of
[(152)](RESOLVENT.md#projected-resolvent). This time
the derivative replacement on the incoming vector
uses [(173)](INTEGRATED.md), with its coefficients
divided by the derivative norm. Thus
$$
 \|(G/\gamma+e)P X\psi_\sigma
                  -(2i/\lambda)P C_f\psi_\sigma\|
 \le C\left((\lambda^{-1}+\varepsilon_s)e+\lambda^{-2}\right).
$$
All other estimates there already have this precision.

Write $J(e)=1+\log_+(1/e)$. For $e\le1$ start
the resolvent sum at $b_0=\max(e,1/\lambda)$.
The contribution from $[0,b_0]$ is at most
$C(b_0+q+\theta(\tau))/e$ by (174). Each subsequent
dyadic shell up to one costs at most
$C(1+(q+\theta(\tau))/a)$ at lower endpoint $a$.
There are only $O(J(e))$ shells and their reciprocal
endpoints sum to $O(1/e)$. Because $|\tau|\le C e$
on the chosen compact set, $\theta(\tau)\le C e J(e)$.
Use the trivial bound above one, also for $e>1$.
It follows that
$$
          \|(G/\gamma+e)^{-1}P C_f\psi_\sigma\|
                                    \le C(J(e)+q/e).
$$
Restore the discarded weight and measurement as
after (152). The occupation is at most
$$
       \min\left(1,C\left[\varepsilon_s^2+
                    J(e)^2/\lambda^2+q^2/(\lambda e)^2\right]\right).
$$
The mean of $J(e)^2$ is bounded by the count
$C(1+Ny)$ below $y$ and the lower grid bound
$e\ge c/N$ from the antiperiodic nodes.
The last term after capping has mean $O(q/\lambda+1/N)$.
Consequently
$$
             d_N\le C(\varepsilon_s^2+\lambda^{-2}
                                        +\sqrt{d_N}/\lambda).
$$
Use the [centred energy bound](CENTRED.md) (167).
Its right side for $\varepsilon_s^2$ is at most
$C(\sqrt{d_N}/\lambda+\lambda^{-2})$. The quadratic
inequality proves (180), including the same rate
for the squared errors in (121). Equation (167)
now proves the energy assertion. For the entropy
use the [interval transfer](ENDPOINT.md#transfer-to-physical-entropy)
with $\ell d_N=o(1)$, active density $O(\lambda^{-4})$
and $\ell^2/N=o(1)$, giving (178).

## Overlap and two spectral cutoffs

Let $\lambda\le R\le\lambda^2$, $|h|\le C p^2$
and take the words of [(165)](NEAR_SQUARE.md).
Uniformly for $1/\lambda\le b\le1$,
$$
 \begin{split}
 &\|G P_b W\psi_\sigma-P_b(\mathcal L_\sigma W)\psi_\sigma\|\\
 &\hspace{23mm}\le C p^2(b+R^{-1/2}+\theta(\tau)).
 \end{split}                                                    \tag{181}
$$
Here $\mathcal L_\sigma$ is the derivation of (118).
For the cubic with no extra factors to the right,
(174) and (180) apply. To pass through right factors,
repeat the quadratic estimate in (165). The measured
annihilation error is now $O(1/\lambda)$, and
the scalar term is $O(\theta(\tau)+1/N)$ by the
same harmonic sum as in (174). The parity replacement
costs $O(\log(2+\lambda)/R)=O(R^{-1/2})$ by (150).
Together the cubic costs at most the right side
of (181).

For the derivative term in (99)–(100) the common
replacement still costs $O(p^2\log(2+\lambda)/R)$,
which is also $O(p^2/\sqrt R)$ here. The response
error of (68) on that derivative is $O(p^2/R)$.
The sign replacement and its change to the limiting
value cost $O((\gamma/R)(\lambda^{-1}+|\tau|))$
by (180) and the Lipschitz estimate at zero.
Moving the common factor through a packet and
the incoming generator both fit (181). This proves
the estimate, with no assertion that the derivative
replacement (173) holds in operator norm.

To retain the vector norm when $\lambda\ll R\le\lambda^2$
and $|h|\le C\gamma/R$, take $b=1/\lambda$ and
$b'=1/\sqrt\lambda$. Outside $P_{b'}$ the discarded
norm is $O(1/\sqrt\lambda)$ as in (118). Between
$P_b$ and $P_{b'}$ divide (181) at $b'$ together
with the leading generator norm by $p^2$. This costs
$$
       O\left(\lambda/R+\lambda^{-1/2}
                                +R^{-1/2}+\theta(\tau)\right)=o(1).
$$
In particular $\|(I-P_b)W\psi_\sigma\|\to0$ at
the smaller cutoff, even though a single use of
the unprojected cubic norm would give only $O(1)$.

In (179), the error (181) at $b=1/\lambda$, divided
by $\gamma/R$, is
$$
 O\left(R/\lambda^2+\sqrt R/\lambda+
                                  \log(2+R)/\lambda\right)=o(1)
$$
since $|\tau|\le C/R$. As in (166) this proves
the full propagation and spectral statements when
$R/\lambda\to\infty$. For $R=O(\lambda)$ use (101)
directly. These two cases suffice by subsequences.

## Positive spin spectrum

Use (71) if $|h|/p^2$ is bounded below. On sequences
with $h=o(p^2)$ take
$$
          R=\kappa\gamma/(p^2/\lambda+|h|),
             \qquad 0<\kappa<1 .
$$
Then $R/\lambda\to\infty$ and $R\le\kappa\lambda^2$.
For the [two even bump vectors](GENERATOR.md#positive-spectral-weight-below-the-quadratic-scale)
of lengths $R,M_0 R$ with fixed $M_0>2$, projected
at $b=1/\lambda$, both norms tend to $1/\sqrt2$
by the two-cutoff estimate. In units $\gamma/R$,
(181) costs at most $C(\kappa+\sqrt\kappa)+o(1)$
and the detuning costs at most $C\kappa$, uniformly
in fixed $\kappa$. Thus the generator matrix
element between these vectors is bounded below in
modulus by $c\gamma/R$ for sufficiently small fixed
$\kappa$, using the fraction $1/M_0$ of the derivative
on the second bump as in (163). Both generator norms
are $O(\gamma/R)$. Apply [(72)](GAP.md), which
discards exact zero modes. This proves (177).

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
