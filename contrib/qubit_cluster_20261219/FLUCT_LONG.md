# One third of the long-interval logarithm on occupied qubits

**[Proved in ordered limits.]** Take a strictly occupied branch of
[the physical qubit problem](FLUCT_FIELD.md) at zero limiting
scaled temperature. Fix the limiting $p,A,h>0$ there. Take the
thermodynamic limit first. Write $Z=\sqrt{\log(1/\lambda)}$
and let $S_\lambda(l)$ be the interval entropy on
$\lfloor lZ/\lambda\rfloor$ consecutive sites, averaged over
number phase **before** taking entropy. Then
$$
 \boxed{\displaystyle
  \lim_{l\to\infty}\lim_{\lambda\downarrow0}
       \frac{S_\lambda(l)-\tfrac12\log Z}{\log l}=\frac13 .}     \tag{LIL4}
$$
Averaging here means one common number rotation on the whole
interval, leaving each count block unchanged. The result holds
for the **actual** entropy in either of the following settings.

* At zero temperature or along a limit to it, assume
  $|k|Z^{3/2}/(\lambda\sqrt{\log Z})\to\infty$
  as in [the dephasing theorem](FLUCT_DEPHASE.md).
* At positive temperatures with $t\to0$, assume
  $t\ge\lambda^\eta$ for sufficiently small fixed $\eta>0$
  as in [the entropy comparison](FLUCT_ENTROPY.md#temperature-and-vacuum).
  This permits zero tilt.

Keep the other qubit hypotheses, in particular $|k|=O(\lambda)$.
For the symmetric gas the number-averaged form uses the same
precision as (FE1). There is no growth rate asserted for $l$
relative to $\lambda^{-1}$. This does not identify a
fixed-coupling microscopic Virasoro charge. The actual
untilted ground-state phase remains open.

## Computing the coefficient

The inner limit after subtraction in the numerator is
$$
    \tfrac12\log(2\pi e_{\rm nat} V)+\mathcal S(\sigma)
$$
by [(FE1)](FLUCT_ENTROPY.md) with $a=1$ and continuity
at $t=0$. Put $m=\sqrt{2A/h}$ and $L=ml$. From (FF1),
$$
 \frac{m V}{p}=
   \frac2\pi\int_0^\infty\frac{1-\cos(Lq)}{q\sqrt{1+q^2}}\,dq
       =\frac2\pi\log L+O(1).
$$
Indeed the portion above one is bounded, replacing the square
root below one costs a bounded error, and the oscillatory
integral between $1/L$ and one is bounded by integration by
parts. The count alone adds only $\tfrac12\log\log L+O(1)$
after subtraction.

Use [the conditional entropy formula (LIB4)](FLUCT_BOUNDARY.md#entropy-and-the-integral-endpoint).
For each fixed $0\le u<1$, the
[determinant reduction (LID2)](FLUCT_DET.md) and
[linear-zero formula (LIH1)](FLUCT_FISHER.md) give
$$
 \log(mV/p)+F_L(u)
   =\left[\tfrac12+\frac{2}{\pi^2}\operatorname{arctanh}^2 u\right]
                         \log L+O_u(1).                          \tag{LIL5}
$$
After division by $\log L$ the value at zero is bounded,
and (LIB5) dominates the increment by $C/\sqrt{1-u^2}$.
Integrate (LIL5) with $du/2$ using dominated convergence.
The integral of $\operatorname{arctanh}^2 u$ is $\pi^2/12$
on the unit interval. Substitute $u=\tanh y$ and expand
$\operatorname{sech}^2 y=4\sum_{j\ge1}(-1)^{j-1}j e^{-2jy}$,
absolutely integrable termwise after multiplication by $y^2$.
Thus the coefficient is $1/4+1/12=1/3$. Since
$\log L=\log l+O(1)$, this proves (LIL4).

Equivalently one may subtract the entire entropy at a fixed
positive scaled reference length, in the same state at the
same couplings. This removes the common count offset without
using its explicit size. At coexistence (FE1) gives the same
calculation weighted by the occupied probability if one
subtracts the **actual** $a\log Z/2$ at each step, assuming
$a$ has a limit. The limiting massive vacuum has zero
entropy at $t=0$ and the mixing term is bounded.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
