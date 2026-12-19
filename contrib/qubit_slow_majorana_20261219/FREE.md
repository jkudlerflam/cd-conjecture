# A second coefficient through the thermal scaling curve

**[Proved.]** Use the [thermal window](THERMAL.md).
Uniformly for $(\tau,\theta)$ in any compact subset
of $\mathbb R\times(0,\infty)$, including across
the curve (21), the physical free energy is
$$
 f(g,\tau\gamma,\theta\gamma)
     =-s+\gamma E_\theta(\tau)-p^2 C(\tau,\theta)+o(p^2),
 \qquad p=|g|,\quad\gamma=p^2\log(1/p),\quad s=2/\pi .            \tag{74}
$$
Use $d=\pi z_*(\tau,\theta)/2$ and the connected slow
structure measure in the [thermal references](GIBBS.md),
centring separately in each sign and averaging over
origins. Then
$$
    C=\frac{d^2}{\pi}\left(\log(4/d)-\tfrac12\right)
                   +\int D_0(q)\,d\nu_{\rm fl}(q),               \tag{75}
$$
where the first term vanishes at zero and $D_0$
is [the same kernel (40)](SECOND.md). At exact
exchange cancellation the constant on and above
the curve and the first singular correction below it
are explicit:
$$
 \begin{split}
 C(0,\theta)&=\tfrac12-1/\pi\qquad(\theta\ge2/\pi),\\
 C(0,2/\pi-\eta)&=\tfrac12-1/\pi
                      +\tfrac14\eta\log(1/\eta)+O(\eta).
 \end{split}                                                     \tag{76}
$$
These are statements about the coefficients in a
weak-coupling expansion. Uniform $o(p^2)$ control
does not permit differentiating the remainder
at the curve.

## Thermal input along moving parameters

Take any sequence in the compact set converging
to $(\tau_0,\theta_0)$ and invariant states within
$o(p^2)$ in free energy density. In particular one
can use thermal minimizers, or limits of long
finite-volume states. Use the actual entropy rate
$s_{\rm ph}$, the uniform slow mean $b$ and put
$$
       w_*=\pi(\tau b-\theta s_{\rm ph}-E_\theta(\tau)).
$$
The needed changes to [the proof of (38)](SECOND.md)
are as follows.

1. The estimate of $N_y$ in the proof of (70)
   is uniform, giving density $O(p)$ and
   $s_y=O(p\lambda)$. The tangent comparisons
   in the proof of (23) give $b$ and $s_{\rm ph}$
   tending to the two values at the limiting
   parameters. Indeed the minimum has continuous
   first derivatives also on the curve. Thus
   $w_*\to d(\tau_0,\theta_0)^2$ by the identity
   following (26).
2. For $p\le u\le1$,
   $$
   W(u)\le w_*+C u^{4/9},\qquad
      \int_p^1|W(u)-w_*|\,du/u\le C .
   $$
   These are the estimates in the proof of (70),
   absorbing $p\lambda$ into $u^{4/9}$. In
   particular (37) holds and the kernel proof
   only uses these estimates for $u\ge p$.
3. The local limit (69) holds at the limiting
   parameters. For detail, on compact parameter
   sets as above the scalar function
   $\pi z^2/4-F_\theta(\tau,z)$ is uniformly
   strictly convex in $z^2$ on bounded sets.
   Indeed the strictly negative derivative of
   $(\partial_z F_\theta)/z$ in $z^2$ is continuous
   including at zero and bounded away from zero
   there and throughout any such compact set.
   Its excess therefore controls
   $(z^2-z_*^2)^2\ge(|z|-z_*)^4$ even at a minimum
   on the boundary. The proof of (25) and (70)
   gives fourth-power concentration uniformly on
   the measurement block. For positive limiting
   $d$ this suffices for the measured relative
   entropy per site to vanish. If $d\to0$, use
   no sign measurement and the uniform slow
   Gibbs reference at the actual $\tau,\theta$.
   Then $\langle D_R^2\rangle=o(1)$ in (70)
   and $E_\theta(\tau)+F_\theta(\tau,0)=o(1)$.
   This again gives vanishing relative entropy
   per site. The restriction proof of (73)
   applies with uniform covariance bounds, first
   keeping the separation fixed, then increasing
   it. This proves the local claim. Consequently
   (42) holds in the limit with the thermal
   connected measure, now of exponentially
   decaying Fourier coefficients.

## Matching the second coefficient

For the lower bound subtract $\theta\gamma s_{\rm ph}$
from both sides of (44). All its operator estimates
use only the active density bound, which has just
been supplied. For (45) use the two estimates
above, with $a(u)=C u^{4/9}$, and the local limit
for the kernel away from the peak. In particular
the estimate on the annulus from $p\sqrt M$ to
$\eta$ and the integrable error at small radius
remain valid. The low-mode argument (46) uses
$W(2Mp)\le d(\tau_0,\theta_0)^2+o_M(1)$ from
the same bounds. It allows the limiting $d$ to
be zero by first taking positive $\rho$. The
logarithmic term combines exactly:
$$
  h b-\theta\gamma s_{\rm ph}-\gamma w_*/\pi
                                =\gamma E_\theta(\tau).
$$
The remaining integrals give (75) at the limiting
parameters as in the proof following (46).

For the upper bound use the product trial of (20)
at the actual parameters. Its entropy is the slow
Gibbs entropy, and its unrotated second coefficient
is the first part of (75) by the active vacuum
expansion after (46). Apply the finite-range
unitaries of (47) to this mixed trial. They preserve
the entropy exactly. The vanishing of the two
first commutator expectations holds since the
active factor is still a vacuum and the slow state
is a product factor. All remainder bounds are
in norm. At fixed polynomial degree the local
limits now use the slow Gibbs state at
$(\tau_0,\theta_0)$. In evaluating (47) insert
any spectral decomposition of this slow density
matrix. The active energy denominators do not
depend on either slow index. Summing both the
final slow states and the initial probabilities
therefore gives exactly the thermal connected
bond weights, with the means subtracted before
the rotation. The same monotone kernel limit
gives the second part of (75). This proves (74)
along the chosen sequence. Continuity of (75)
by exponential covariance decay and compactness
give the uniform statement.

## Fourier weights and the singular term

The Fourier coefficients of $D_0(\pi+v)$ are
$$
 d_n=\frac2\pi\int_0^1\frac{x^{2|n|}}{1+x^2}\,dx
                           -[n=0]/\pi .
$$
Indeed $\pi D_0+1$ equals
$\int_0^1(1-u^2\cos^2(v/2))^{-1}\,du$.
For $0<u<1$ the integrand has coefficient
$r^{|n|}/\sqrt{1-u^2}$ by the geometric series,
with $r=(1-\sqrt{1-u^2})/(1+\sqrt{1-u^2})$.
The mean is integrable, so one can integrate
the series coefficient by coefficient. Put
$u=\sin t,\ x=\tan(t/2)$ to obtain the formula.
The weight on the actual connected correlation
at displacement $n$ is $(-1)^n d_n$.

At $\tau=0$ and $\theta\ge2/\pi$ the slow state
is maximally mixed, so only the contact survives,
giving $d_0=1/2-1/\pi$. Below the curve the
fluctuation part changes by $O(z_*^2)$ since the
averaged correlations are even in $z$ by translation
and analytic near zero. The same strip argument
as in (72) gives uniform exponential bounds on
their first two derivatives by taking a small
complex neighbourhood of the parameters.
At $\tau=0$ expand the integral in (20):
$$
 F_\theta(0,z)=\tfrac12\theta\log2+\frac{z^2}{2\theta}
                         -\frac{z^4}{4\theta^3}+O(z^6).
$$
Thus $z_*^2=(2/\pi)\eta+O(\eta^2)$ and
$d^2=(\pi/2)\eta+O(\eta^2)$. The first term
of (75) proves (76).

## Checks

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 thermal_second.py` with NumPy and
SciPy in about a second. The [script](thermal_second.py)
checks the first ten weights against quadrature,
the staggered mean against the scalar minimizer
and the coefficient on two grids at twelve
parameter pairs. It also checks the approach
to the logarithmic prefactor. [Output](thermal_second.txt).
