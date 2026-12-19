# Resolving the extra mode in physical free energy

**[Proved, simultaneous limits.]** Fix the data of
[the propagating beta model](BETA.md), with strict
path and spacing assumptions as in the
[wall theorem](../d4_crossings_20261219/WALLS.md),
$e>0$ and $b=n+4$. Assume the active symbol has
$2N>0$ simple zeros and no others. Let $a_*$ be the
positive tuning in that note. Allow
$$
    a=a_*(1+\delta),\qquad |\delta|\le\delta_0
$$
for a sufficiently small fixed $\delta_0$. In particular
this includes both eight-bit examples, $N=8$, at
physical $d=4$. Denote the critical beta speed by $v$.
Write $\Delta=\lambda^2$, $\rho=\lambda^3+1/U$,
$\xi=\rho/\Delta$. For thermodynamic free energy $f$
per $b$ sites, including all sectors, as $\lambda\downarrow0$
with $\sqrt\xi\ll u=T_{\rm phys}/\Delta\ll1$ one has
$$
 \frac{f(0)-f(T_{\rm phys})}{\Delta u^2}
   = D_\alpha + \frac{1}{v}\Phi(v|\delta|/u)+o(1),\qquad
 D_\alpha=\frac{\pi}{24}\sum_{j=1}^{2N}|v_j|^{-1},
$$
where $v_j$ are active slopes in cell momentum and
$$
 \Phi(x)=\frac1\pi\int_0^\infty
                 \log(1+\exp(-\sqrt{x^2+y^2}))\,dy .
$$
Thus $\Phi(0)=\pi/12$ by the alternating inverse-square
sum, and $\Phi$ decreases to zero. One can take
$U\ge\lambda^{-3}$ and $\sqrt\lambda\ll u\ll1$.
The small numerical velocities strongly affect onset.
This result concerns a moving temperature window.

For the two eight-bit choices the [interval evaluation](beta.txt)
gives the following rounded values, with
$D_\alpha\simeq 2.40364393\,10^{39}$ in both.
At $\delta=0$ the total coefficient is
$1.00344978\,10^{55}$ in the tied case and
$2.70409999\,10^{39}$ in the speed-adjusted case.
These follow from the [same check](beta.py) as for
[the speeds](BETA.md#eight-bit-certificate-and-costs).
The paired zeros at opposite momenta have equal
absolute speeds.

## Local comparison with a moving high wall

Here are details justifying use of the physical estimates
even when $U\lambda$ diverges. Keep the **whole** high
operator at $\kappa=1/4-\lambda a$ in
[local elimination](../d4_crossings_20261219/LOCAL.md).
Its fault tests, diagonalizing basis and kernel are
independent of $\kappa$ and its positive bounds hold
uniformly by termwise comparison. Every local inverse
and its first two derivatives stay bounded on a compact
neighborhood of $1/4$. The source has the same group
exchange, kills every allowed XY on reverse input,
and has the [same action on the regular subspace](SPARSE.md#equality-on-every-high-ground-input).
The phased hops still flip at most one group.
Consequently the [mixed term estimate](../d4_crossings_20261219/SCALES.md#group-selection-for-the-mixed-term)
and all the $O(\rho)$ error bounds are uniform. In
particular one never expands $U\kappa$ as a small
bounded perturbation.

Expand only the lifted return through order $\lambda^2$,
with local remainder $O(\lambda^3)$. Its first term
is the contact at $1/4$, scalar in the perfect path
multiplets. The derivative at order two is bounded
on the whole lift and gives the scalar and beta link
of [the derivative calculation](BETA.md#first-derivative-of-the-wall-return)
in a perfect buffer. Both equal-group data terms have
bounded lifts at order two. The second may have
matrix elements to other wall labels. Only its
perfect ground compression enters at this order.
Use the [two-label comparison](../d4_crossings_20261219/TWO_BLOCKS.md#matrix-estimate)
with the full suffix retained, $\nu=1$. Its weak
rotation removes the same first-order defects as at
$a=0$, and its second-order projected return uses
only that same first-order operator. Include the
derivative and both direct data terms in the projected
second coefficient. The new terms have bounded range,
so residual entries on an imperfect endpoint still
cost $C_\epsilon\lambda^4$ per site after payment
from the coarse defect price. This proves (14) and
its upper compression there with the present spin
chain $X_\delta$, the appropriate scalar $A_\delta$
and the above $\rho$. Here $X_\delta$ includes all
$n$ spins per cell and the common parity twist.
All constants can be uniform in the indicated range
of $\delta$.

It follows by [the repaired spin trace](../d4_crossings_20261219/TWO_LIMITS.md#general-comparison-and-finite-spectra)
that $f(T_{\rm phys})=A_\delta+\Delta f_{X_\delta}(u)$
up to $O(\rho+T_{\rm phys}e^{-c/T_{\rm phys}})$ at
small temperatures, including zero. The error is
$o(\Delta u^2)$ in the claimed window. The comparison
at zero uses the same parameters as at positive
temperature.

## Cone and integral

In the beta matrix $M$ the corner amplitude is
$(O/E)(1+\delta)$. In a fixed small neighborhood
of zero momentum the lowest positive energy has
the form
$$
  h_\delta(k)=v R(k,\delta)
       \sqrt{\delta^2+2(1+\delta)(1-\cos k)},\qquad R(0,0)=1 .
$$
Indeed $R$ is the critical product of the nonzero
singular values divided by their moving product.
The complementary spectral subspace of $M^*M$ is
isolated and positive, so this ratio is positive
real analytic, including at internal degeneracies.
The other energies there and the beta energies
away from zero stay separated from zero.
The signed pair $\pm h_\delta$ contributes once in
[the Majorana integral](../d4_crossings_20261219/MATCHING.md#thermal-comparison).
For $v|\delta|/u$ tending to a finite value use
$k=uy/v$ and dominated convergence with an
exponential bound in $|y|$. For a ratio tending
to infinity the same integrand goes to zero by
the two-sided cone estimate. Subsequence extraction
gives the stated moving-argument formula.

## Uniform finite ring estimates

On either twist the beta modes of energy $\le x$
number at most $C(1+Jx)$, uniformly by the cone.
The same holds for the active modes. The sea
correction is $O(1/J)$ uniformly. In fact the
derivative of the sum of negative energies has
uniformly bounded variation. This follows for the
soft pair by writing the square root as the
Euclidean length of
$(\delta,2\sqrt{1+\delta}\sin(k/2))$. Its second
derivative off the tip is bounded in modulus by
$C(1+\delta^2/(\delta^2+k^2)^{3/2})$, with a
bounded derivative jump at $\delta=0$. The
other occupied sums are analytic off the fixed
active crossings. Two integrations by parts give
the uniform quadratic Fourier decay. In either
twist an active mode within $O(1/J)$ of zero
can always impose the required total parity.

Thus for $J\to\infty$, $J^2\xi\to0$ on compatible
rings, the [rescaled levels and trace](../d4_crossings_20261219/TWO_LIMITS.md#general-comparison-and-finite-spectra)
match $b$ copies of $J(X_\delta-J f_{X_\delta}(0))$
after physical centering at $J f(0)$ and scaling
by $J/\Delta$. This holds also across detuning on
the scale $1/J$.

Codex GPT-6, 2026-12-19. No independent review.
