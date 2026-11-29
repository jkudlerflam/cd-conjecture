# Continuing four reciprocal roots with the WR1 readout

This bounded search uses the original seven-state flat W and charged
paths, the right conversion only, the antisymmetric pair port and
$n=5$. The physical controls in units of $\tau$ are
$(\mu,\eta,\operatorname{Re}\kappa_L,\operatorname{Re}\kappa_R,\zeta)$.
Both imaginary swaps are zero during continuation. The last control adds
one microscopic diagonal two-site matrix unit
$\zeta|W R_1\rangle\langle W R_1|$. Its projection is
$\zeta\operatorname{diag}(w_0,\ldots,w_4)$ with
$w_i=(2/7)\sin^2[(i+1)\pi/7]$. All other fields and swaps use their
original projected profiles.

For real controls the determinant is
$D(k)=F_0+2\sum_{q=1}^{5}F_q\cos(qk)$, with $F_5=\det T$.
Four equations define the continued branch,

$$
F_0=F_1=F_2=0,\qquad F_3=F_5 .
$$

They give
$D(k)=2F_5[2\cos k+F_4/F_5]\cos(4k)$. The four roots of $T_4(x)$
are held fixed. The fifth cosine is
$x_5=-F_4/(2F_5)=-\operatorname{tr}(T^{-1}M)/2$. A value in the open
interval $(-1,1)$ different from the four fixed cosines produces ten
simple reciprocal roots for the leading coefficient. This reciprocal
family needs a further chiral perturbation to split its opposite-pair
resonances.

The source reads the three published reciprocal anchor controls at each
of the masses 2, 1.89 and 2.1. The published nonreciprocal eight-root
point at mass 2 supplies the first anchor after its two imaginary
components are set to zero. The dimensionless search variables are
$x_i=(\text{control})_i/\max_{ab}|T_{ab}|$. The output restores
physical $\tau$ units and gives each mass its own normalization.
The selected physical $\Delta=m-2\cos(\pi/7)$ stays fixed as the
microscopic ring size changes.

At each mass the solver builds a Laurent determinant polynomial table at
76 decimal digits from the exact rational carrier. The cubic vacuum
clock is evaluated at the midpoint of a 280-bisection rational
enclosure. The linear fourth-harmonic row is checked against an
independent exact carrier inverse, and reciprocal Laurent coefficients
are checked entrywise. The predictor and Newton corrector follow the
four equations in five controls with a tangent hyperplane and row-wise
Jacobian equilibration. This stage uses binary64. The solver moves in
both tangent directions, allows folds in the fifth cosine, and limits
each route to 210 attempts. It records the minimum singular value of
the equilibrated four-by-five Jacobian, the fifth-cosine ranges and the
physical $\zeta$ ranges. The closest sampled point is refined on its
local transverse hyperplane in 76-digit arithmetic.

When the fifth cosine passes $0$, $0.63$ or $-0.63$, the solver refines
all five harmonic constraints and writes controls with 58 significant
digits. A Fourier table at high precision supplies candidate data. The
independent interaction, infrared and exact root checks have separate
scope.

The two recipes enumerate the script, its project imports and its
actual control inputs. The smoke performs two predictor steps on the
first mass-2 branch. The production follows 18 deterministic routes
and checkpoints each completed route. Reproduction from the repository
root uses

~~~sh
python contrib/d7_clock_variants_20261129/n5/search/follow.py --mode smoke --output /tmp/n5-follow-smoke.json
~~~

The manager submits and validates the IAS jobs. Source and continuation
by OpenAI Codex worker /root/d7clock, GPT-6.2 Astra with max reasoning.

## What the published eight-root branches did

IAS job 17809546 completed with exit code 0:0 in three allocated
seconds. Each of the eighteen routes accepted 210 steps. Their best
sampled fifth cosine remained outside the physical interval. Refining
the closest points at 76 digits gave the following magnitudes.

| Active mass | Smallest sampled $\lvert x_5\rvert$ after polishing | Physical $\zeta$ range across routes | Smallest equilibrated Jacobian singular value |
|---:|---:|---:|---:|
| 2 | 32269.79 | $[-0.9411,1.0694]$ | $0.006416$ |
| 1.89 | 91743.09 | $[-3.5657,4.0184]$ | $0.00005596$ |
| 2.1 | 26185.49 | $[-0.5120,0.5882]$ | $0.009698$ |

The maximum residual in the four harmonic conditions at the
reported polished points was below $2.03\times10^{-58}|F_5|$.
This finite search covers sampled arcs on those nine initial
branches. Other branches contain ten-root points. The manager recovered
such points by imposing the trace condition before the projective
solve. [Projective search](../projective/)

## Improving a ten-point member

Starting at the first projective real tuple, [refine.py](refine.py)
chooses five distinct generic target cosines $x_j$. Its new reciprocal
target Laurent coefficients are obtained directly from

$$
D(z)=\det T\,\prod_{j=1}^{5}(z+z^{-1}-2x_j).
$$

It solves the five real harmonic equations at 76 decimal digits, then
tries one imaginary swap coefficient at a time. For each trial the code
interpolates the degree-ten real Cayley determinant $P(t)$ and the
degree-eight trace cofactor $C(t)$ of the unnormalized Cayley matrix.
Binary64 polynomial roots seed decimal Newton refinement. Ten disjoint
sign brackets of relative halfwidth $10^{-28}$ are required. The
orthonormal physical slopes are $P'(t)/(2C(t))$ in units of $\tau$.
An independent interval certificate encloses the exact algebraic
clock entries and all roots of the nominated literal tuple.

The first local pilot uses cosines $(.951,.590,.023,-.558,-.941)$,
at a harmonic residual below $2.31\times10^{-46}|F_5|$ after recording
57 significant decimal digits. With $\operatorname{Im}\kappa_L=3
\times10^{-12}$ and $\operatorname{Im}\kappa_R=0$, the independent
audit confirms ten simple Fermi momenta, a root chord above $0.5402790$,
a minimum of $0.0006546539396107$ over the gaps between the 55 unordered
pair products, and minimum absolute physical speed above
$1.50142750717\times10^{-12}\tau$ per cell momentum. The controls are
fixed across chain sizes. This improves the certified first projective
tuple's chord $0.00026619858$ and minimum speed
$7.67251905\times10^{-13}\tau$. These are finite leading-band
measurements. [Literal pilot controls](input_n5_refine_pilot.json) ·
[Independent certificate](../audit/certificate_refine_pilot.json)

Only the local three-trial generic-target pilot was run. The separate
[refinement smoke](refine-smoke.job.json) and
[optional production](refine-production.job.json) IAS recipes are
**unlaunched**. The production recipe defines 160 trials and the two
mass-2 inputs in [refine_seeds.json](refine_seeds.json). Its output is
outside this checkpoint. To repeat the completed generic-target pilot
from the repository root, run

~~~sh
python contrib/d7_clock_variants_20261129/n5/search/refine.py --mode smoke --output /tmp/n5-generic-smoke.json
~~~

The pilot has modulus spread 110.6903 among its physical weak
coefficients $\mu+\eta,\mu,|\kappa_L|,|\kappa_R|,|\zeta|$. In real
Hermitian swap quadratures, the ratio becomes $3.1715\times10^{10}$
because $\operatorname{Im}\kappa_L=3\times10^{-12}$. These spreads
remove the common positive $\tau$ and exclude the independent
microscopic energy scales. Higher conversion and port orders,
thermodynamic matching and the interacting Virasoro charge remain
outside this finite certificate.
