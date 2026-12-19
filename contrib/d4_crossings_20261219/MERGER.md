# Thermal crossover at the four-state quadratic touching

**[Proved, simultaneous limits.]** In the [positive
two-label example](SECOND.md#a-quadratic-touching-with-the-same-spacing-on-both-sides)
set $w=r^2$, $w_*=r_*^2$, $u=T/\Delta$,
$\Delta=\lambda^2$ and $\xi=\lambda+1/(U\lambda^2)$.
Let $f_w$ be the physical free energy per **eight sites**.
As $u\downarrow0$ and $\lambda\downarrow0$, uniformly
for $h=(w-w_*)/u$ in compact sets,
$$
 \frac{f_w(0)-f_w(T)}{\Delta}
     = u^{3/2}\Phi(h)+D_{\rm lin}u^2+O(u^{5/2}+\xi),             \tag{17}
$$
where
$$
 \Phi(h)=\frac{1}{2\pi\sqrt a}\int_{\mathbb R}
       \log(1+\exp(-|x^2+b h|))\,dx .
$$
Here $a,b$ denote positive expansion coefficients in
cell momentum, with $b$ used only in this note for
the detuning coefficient. The two quadratic zeros
together give the first term and all the simple zeros
give the second. At the touching,
$$
 \Phi(0)=\frac{(1-2^{-1/2})\zeta(3/2)}{2\sqrt{\pi a}}
           \simeq 1.9760144\,10^6,\qquad
 D_{\rm lin}\simeq 4.2512329\,10^{13}.
$$
For $U\ge\lambda^{-3}$ the leading law holds with
relative error tending to zero for
$\lambda^{2/3}\ll u\ll1$, and both coefficients are
resolved for $\sqrt\lambda\ll u\ll1$. At $w=w_*$
the thermal entropy is
$(\tfrac32\Phi(0)+o(1))\sqrt u$ in the first window.
The microscopic wall pattern remains ordered at fixed
sufficiently separated couplings by [wall stability](WALLS.md).
The limits in (17) do not establish a fixed-coupling
transition.

## Calculation

Use the polynomials $q_0,q_2,q_4,d_3$ of
[the crossing test](SECOND.md) and $d=\det D_{\rm joint}$
of [the velocity normalization](MATCHING.md#certified-velocities).
At $k=\pi/2+y$ the alpha excitation symbol is
$8d\sin k\,(S+i z K)$, with $z=-\cot k$,
$S=\operatorname{sym}B_{1,r}$ and $K=\operatorname{skew}B_{1,r}$.
The eigenvalue vanishing there is simple as a
matrix eigenvalue because $d_3(w_*)\ne0$. It depends
analytically on $w,y$ and is even in $y$ by
transposition. Factoring off the remaining eigenvalues
in the determinant gives
$$
  -a y^2-b(w-w_*)+
  O\big((y^2+|w-w_*|)^2\big),\qquad
  (a,b)=-\frac{8d}{d_3(w_*)}\,(q_2(w_*),q_4'(w_*)).
$$
At $3\pi/2$ the entire matrix changes sign. The
[interval evaluation](merger.py) gives
$a\simeq1.19316282\,10^{-14}$,
$b\simeq2.64864945\,10^{-13}$.
The four remaining signed simple zeros correspond to
$t^2=-q_0(w_*)/q_2(w_*)$. They have common absolute
speed $v\simeq1.23163984\,10^{-14}$, giving
$D_{\rm lin}=\pi/(6v)$.

Use [the thermal comparison (16)](TWO_LIMITS.md#general-comparison-and-finite-spectra).
Its constants are uniform on a closed small neighbourhood
of $w_*$ since neither the selected path nor its gaps
change, and the contact coefficients stay bounded.
In the spin integral each signed branch has measure
$dk/(4\pi)$ in Majorana counting. Near either quadratic
point put $y=\sqrt{u/a}\,x$. On bounded $x$ the
logarithm of the thermal factor changes by
$O(u(1+x^4))$ by Lipschitz continuity. Outside a
sufficiently large fixed $x$ and still in the chosen
neighbourhood, both scaled signed energies have the
same sign and magnitude at least $c x^2$ by the
expansion. The error thus gains a factor
$C e^{-c x^2}$ there by the derivative bound.
The integrated remainder is $O(u^{5/2})$. Extending
the leading integral to the whole line has exponentially
small error. At $h=0$ integrate the exponential series
term by term using absolute summability after integration.

At the simple zeros use signed energy as coordinate.
The inverse speed changes by $O(u)$ under the stated
detuning and its variation with energy costs
$O(u^3)$ in free energy by smoothness and exponential
decay. All other portions have a uniform gap.
This proves (17), absorbing the exponentially small
defect term of (16). At $w=w_*$ the thermal entropy
claim follows from secants at $(1\pm s)T$ and then
$s\downarrow0$ by concavity.

Run `python3 merger.py` with
[python-flint](requirements.txt), in under one second.
[Output](merger.txt). Codex GPT-6, 2026-12-19.
No independent review.

In the [physical interval entropy](MERGER_ENTROPY.md)
the paired steps contribute
$\tfrac13\log(1+\ell\sqrt{(w_*-w)_+})$ at leading
logarithmic accuracy. At the touching only the
persistent linear zeros supply a logarithm.
