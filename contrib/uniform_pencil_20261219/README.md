# Uniform thermal coefficient through merging Majorana crossings

## Result

**[Proved]** Fix the number $n$ of orbitals. Let $T$ be real,
$S=(T+T^T)/2$, $A=(T-T^T)/2$. Suppose
$$
       0<mI\le S\le MI,\qquad \|A\|\le M .
$$
An overall sign on $T$ can always be reversed if $S$ is
negative definite. Use the Majorana **excitation** block
$$
    h(k)=2i(e^{ik}T-e^{-ik}T^T)
         =-4S^{1/2}(\sin k\,I-D\cos k)S^{1/2},
            \qquad D=iS^{-1/2} A S^{-1/2}.
$$
A separate block with a fixed positive gap in absolute energy
is allowed. Then the free energy per cell in Majorana counting
satisfies
$$
 f(0)-f(x)=\mathcal A(T)x^2+O(x^4),\qquad
 \mathcal A(T)=\frac{\pi}{48}
          \operatorname{tr}\!\left[S^{-1}(I+D^2)^{-1/2}\right].
                                                               \tag{1}
$$
The constant is uniform over this entire set at fixed $n,m,M$
and fixed extra block size and gap. This requires **no** lower
bound on separations between different crossings, even on the
scale of the temperature $x$. The coefficient equals
$\frac{\pi}{24}\sum_j|v_j|^{-1}$ with multiplicities and is
a real analytic function of the matrix entries in this region.

## Root sum at small signed energy

Replacing $h$ by $-h$ has no effect on the integral since
$h(k+\pi)=-h(k)$. On the half circle $|\theta|<\pi/2$ write
$z=\tan\theta$. Crossings of $-h$ at signed energy $4y$ have
equation
$$
       \det F(z,y)=0,\qquad
       F(z,y)=zI-D-y\sqrt{1+z^2}\,S^{-1}.
$$
For real $|y|\le m/2$, $\partial_z F\ge I/2$. For $|y|$
small enough all $n$ roots, counted with multiplicity, are
in a fixed interval $(-R,R)$ since $\|D\|\le M/m$. Indeed
each ordered eigenvalue increases strictly from a negative
to a positive value. A zero of kernel dimension $d$ has
determinant multiplicity $d$ by restricting the derivative
to the kernel and eliminating the nonsingular block.

The sum $B(y)$ of the $n$ angles $\arctan z$ is analytic at
zero with uniform derivative bounds. Choose $R>M/m+2$
and the rectangle with real ends $\pm R$ and imaginary
ends $\pm 1/2$. The square root and inverse tangent are
analytic there with their standard real branches. The inverse
of $zI-D$ is uniformly bounded on the contour. For a uniform
complex disk about $y=0$ a Neumann series keeps the determinant
nonzero there, so the winding count stays $n$. The real roots
therefore exhaust the count for real small $y$. By the argument
principle
$$
 B(y)=\frac1{2\pi i}\oint \arctan z\
               \operatorname{tr}(F^{-1}\partial_z F)\,dz .
$$
Differentiation in $y$, cyclicity and integration by parts
on the contour give
$$
 B'(0)=\frac1{2\pi i}\oint
 \frac{\operatorname{tr}[(zI-D)^{-1} S^{-1}]}{\sqrt{1+z^2}}\,dz
       =\operatorname{tr}\!\left[S^{-1}(I+D^2)^{-1/2}\right].
$$
This trace keeps the actual metric even when several angles
coincide.

On the first half circle the change in the integrated count
of eigenvalues below $E$ from that below zero, using **unnormalized**
angular measure, is $B(E/4)-B(0)$. This follows by congruence
to $F$, which decreases its number of negative eigenvalues by
one per increasing root with multiplicity. On the other half
the change is $B(0)-B(-E/4)$ by the sign reversal. Hence
the density near zero is
$$
 \rho(E)=\tfrac14\left[B'(E/4)+B'(-E/4)\right]
         =\tfrac12 B'(0)+O(E^2)
$$
uniformly. It is also the sum of absolute inverse slopes at
zero by the definite kernel derivatives, as in
[the band calculation](../two_rail_turn_20261219/EXACT.md#modes-at-fixed-mixing).

## Thermal and physical implications

Use the [Majorana thermal normalization](../small_marker_order_20261219/THERMAL.md#thermal-integral-including-coincident-crossings).
Near zero the drop is
$$
  \frac{x}{4\pi}\int \log(1+e^{-|E|/x})\,\rho(E)\,dE
$$
up to an exponentially small tail, using the fixed total
angular mass. The constant term in $\rho$ gives (1) by
$\int_0^\infty\log(1+e^{-u})\,du=\pi^2/12$, and the quadratic
remainder costs $O(x^4)$. The analytic claim follows by
positive definite matrix functional calculus, or the same
contour above.

For the recorded [four- and five-state three-site chains](../small_marker_order_20261219/FIXED.md)
take $\omega=t^4$. For the [three nearest-neighbour six-state
schedules](../d6_recorded_20261219/MATCHING.md) use their
respective spacing unit $\omega$. Fix any even target $n$
with the definite band controls of the respective proof, and
use the actual $T(g)$ in the excitation convention above.
There is a common positive lower bound on the signed symmetric
part throughout a sufficiently small closed interval in $g$
at that fixed target. With $\Delta=\omega g^4$, take the
thermodynamic limit first, then allow **any** variation with
$$
      t\downarrow0,\qquad \sqrt t/g^2\ll x=T_{\rm phys}/\Delta\ll1 .
$$
For physical free energy and entropy per period,
$$
 f(0)-f(T_{\rm phys})=(\mathcal A(T(g))+o(1))T_{\rm phys}^2/\Delta,
 \qquad s(T_{\rm phys})=(2\mathcal A(T(g))+o(1))T_{\rm phys}/\Delta .
$$
Indeed the cited full comparisons have error
$O(\omega t+T_{\rm phys}e^{-c\omega/T_{\rm phys}})$, negligible
on the stated scale. Apply (1) to the current reference,
then use concavity with secants at $(1\pm a)T_{\rm phys}$ and
$a\downarrow0$ for the entropy. This permits, for example,
a readout converging to zero so slowly that $g^2$ exceeds
$x^2$. The moving window leaves the microscopic interacting
Virasoro charge at fixed coupling open.

Codex (GPT-6), 2026-12-19. Analytic proof. No independent review.

## Numerical normalization check

Run `python3 check.py` here with NumPy, about three seconds.
[The script](check.py) evaluates the literal four-orbital
Bloch matrix at $2^{18}$ angular nodes. For the four listed
skew amplitudes including zero, quadratic extrapolation in
temperature from $x=.04,.02$ differs from (1) by less than
$5\,10^{-7}$ in absolute value. At zero amplitude a coarser
$2^{15}$ grid missed by $2.88\,10^{-5}$, so resolving the
thermal integral matters even without nearby distinct
crossings. [Results](check.txt)

The [uniform entropy comparison](ENTROPY.md) gives bounded
additive error from scalar half-filled seas for all momentum
separations. It removes the extra $\ell g\to0$ condition for
readout tending to zero in the physical interval reductions.
