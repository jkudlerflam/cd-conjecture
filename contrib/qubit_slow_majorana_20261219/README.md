# A logarithmic energy gain and staggered correlations on physical qubits

**[Proved, thermodynamic weak-coupling asymptotics.]**
On one qubit per site set
$$
 A_j=X_jY_{j+1},\quad B_j=Y_jX_{j+1},\qquad
 H(g,h)=\sum_j\big[A_j+(s g+h) B_j+g Z_j Z_{j+1}\big],
                   \qquad s=2/\pi .
$$
These are three Pauli monomials in a uniform Hermitian
nearest-neighbour Hamiltonian. There are two real controls
after fixing the scale, reduced to one on $h=0$.
Here $h$ detunes the **exchange**, with no on-site field.
On $h=0$ the nonzero coefficient ratio in this expansion
is $\pi/(2|g|)$ at small $g$. All three two-spin products
survive removal of a constant and telescoping shifts.
This treats the [slow-Majorana part of the field-free
question](../qubit_minimal_terms_20261117/README.md).
The $s g B$ term cancels the first-order induced hopping
of the initially free Majoranas.

The [squared logarithm estimates](SQUARED_LOG.md)
give $\Delta_{\rm spin}\le C(g^2/\lambda+|h|)$ with
$\lambda=\log(1/|g|)$, including for the positive even
spin spectrum. Both physical entropy and the continuum
packet limits hold on lengths $1\ll R\ll\lambda^2$ in
their respective detuning regimes. The proof also bounds
the remainder in the two energy coefficients by
$O(g^2/\lambda)$ at bounded scaled detuning. The
intermediate bounds below record steps in these proofs.

Put $p=|g|\downarrow0$. The unrestricted thermodynamic
minimum energy per site is
$$
           e(g,0)=-\frac2\pi-\frac4{\pi^3}g^2\log(1/p)
                                               +O(g^2).          \tag{6}
$$
Moreover, for any fixed $0<\alpha<1$ and $1\le R\le p^{-\alpha}$,
a translation-invariant ground limit satisfies
$$
 \left\langle\left(\frac1R\sum_{j=1}^R(-1)^j B_j\right)^2
                      \right\rangle
          =\frac4{\pi^2}+O_\alpha\left(\frac1R+
                                       \frac1{\log(1/p)}\right).  \tag{7}
$$
In particular the staggered bond average has asymptotically
maximal mean square on all growing blocks in this window.
The statement also holds for invariant states with energy
density within $O(p^2)$ of the minimum. The constants can
depend on the energy-error bound. This is a claim about
growing distances as $p\to0$. It proves neither spontaneous
order at fixed $p$ nor a Virasoro charge.

A useful coarser bound, uniform for $|h|\le1$, is
$$
       -s-s|h|-C p^2\log(1/p)\le e(g,h)\le -s-s|h|.             \tag{8}
$$
In particular for the **two-term** $XY+g ZZ$ model this
gives $e=-2/\pi-4|g|/\pi^2+O(g^2\log(1/p))$.

## Structure-factor bound

Use [the full-space square estimate](SQUARE.md) on $L$
a multiple of four. At a given $p$ we take $L$ arbitrarily
large before any small-$p$ limit. A bounded choice of seam
does not affect the density. For any normalized state define
$$
        w(q)=\langle\widehat B(q)^\dagger\widehat B(q)\rangle,
       \qquad W(u)=\sum_{|q-\pi|\le u}w(q).
$$
These are positive weights of total mass one by Parseval
and $B_j^2=I$. There is the sharper universal estimate
$$
                     W(u)\le s^2+C u^{2/3},\qquad p\le u\le1 .    \tag{9}
$$
Indeed average the square in (7) over all starting positions,
using the seam version of $B$. For $R<L$ this equals
$$
          \sum_q w(q)
          \left|\frac1R\sum_{j=1}^R e^{i(q-\pi)j}\right|^2 .
$$
The factor is at least $1-C R^2 u^2$ for $|q-\pi|\le u$
by expanding the double sum in cosines.
On any such interval the alternating $B$ sum has norm
at most $sR+C$. To see this, change signs of the $x$
Majoranas along that open path to remove all signs on
the edges. The positive path eigenvalues are
$2\cos(\pi l/(R+2))$ for integers $1\le l<(R+2)/2$ by
the sine eigenvectors. Their sum bounds the norm and
equals $sR+O(1)$ by a Riemann sum. Thus take $R$ of
order $u^{-2/3}$ to get (9) at small $u$ and use mass
one otherwise.

By the logarithmic weight bound (2), integrating (9)
gives
$$
         \sum_q D(q) w(q)
          \le C+\frac1\pi\int_p^1 W(u)\frac{du}{u}
          \le \frac{s^2}{\pi}\log(1/p)+C.                         \tag{10}
$$
Together with (1) this proves the lower estimate in (6).
It gives the lower bound in (8) too since the norm of the
uniform $B$ sum is at most $sL+C$ by cutting one edge.
The estimate keeps the anticommutation of adjacent $B$'s.
Bounding the near-$\pi$ mass by one would lose the leading
coefficient.

## Matching trials

The two sets of Majorana bilinears have independent
expectations in product trials. Explicitly, on the full
$2^L$ spin space represent all $y$ on a Fock factor of
dimension $2^{L/2}$ and all $x$ by the parity on that
factor times Majoranas on the other factor of the same
size. This realizes the Clifford relations and gives a
unitarily equivalent representation, since products of
the $2L$ generators are a trace-orthogonal matrix basis.
These trials use the two independently chosen seams of
[SQUARE.md](SQUARE.md), with a bounded energy cost on
the actual spin ring.

For (8) take the $A$ vacuum with
$\langle A_j\rangle=-s_L$ and a minimizing state of the
uniform $h B$ sum. The interaction expectation cancels
the added hopping in density since $s_L\to s$.
For (6) take the second factor minimizing
$\sum_j(-1)^j B_j$. The signs can be removed by on-site
Majorana signs on this ring since their product is one.
It has $\langle B_j\rangle=-s_L(-1)^j$ by translation
invariance in the uniform gauge, or directly by the
antiperiodic Fourier vacuum. Then minimize the active
chain with alternating coefficients $1-(-1)^j g s_L$.

For alternating coefficients $1\pm d$ its density is
$$
           -F(1,d),\qquad
 F(a,d)=\frac2\pi\int_0^{\pi/2}
               \sqrt{a^2\sin^2 k+d^2\cos^2 k}\,dk .              \tag{11}
$$
Indeed at cell momentum $2k$ the magnitude of the
off-diagonal hopping $(a+d)-(a-d)e^{2ik}$ is twice
the integrand. The minimum is minus the sum of the
positive single-particle eigenvalues of the imaginary
hopping matrix with one such value per two-site cell.
Dividing by length gives (11). For $d\to0$ this gives
$$
               F(1,d)=s+\frac{d^2}{\pi}\log(1/|d|)+O(d^2).
$$
Below $k=|d|$ the change in the integral is $O(d^2)$.
Above it the first correction is
$d^2\cos^2 k/(2\sin k)$ with integrated remainder
$O(d^4\int_{|d|}^{\pi/2} k^{-3}dk)=O(d^2)$.
Substituting $d=g s$ proves the required upper estimate.

## Growing staggered blocks

At $h=0$, a near-minimizer as in the claim must satisfy
$$
                 \int_p^1(s^2-W(u))\frac{du}{u}\le C
$$
by (1), (2) and (6) after taking large $L$. More precisely
there is an extra $O(1/(p^2 L))$ for the seam plus the
vanishing energy-density error divided by $p^2$.
The negative part of the integrand against this measure
is bounded in integral by (9). For any $\alpha<\beta<1$
monotonicity on $[p,p^\beta]$ therefore implies
$$
            W(p^\beta)\ge s^2-\frac{C}{(1-\beta)\log(1/p)}
$$
up to terms vanishing as $L\to\infty$ at fixed $p$.
The squared window factor for $R\le p^{-\alpha}$ is
at least $1-C p^{2(\beta-\alpha)}$ on this momentum
interval. Applying the earlier spatial-average identity
gives the lower bound in (7), with the path norm giving
the upper bound. For an invariant state on the infinite
chain one may use its restriction to $L$ sites as the
trial density matrix in (1). The seam affects only
$O(R/L)$ of the translated block observables. This also
proves the assertion without a finite-volume choice of
symmetry-breaking states.

## Checks

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 square.py` here with NumPy in under a
second. The [script](square.py) checks the Fourier
expansion and completed-square matrix inequalities on
the entire four- and eight-spin spaces for both signs.
It compares the staggered susceptibility weight at
$p$ and $p/2$, with the ring length doubled at the
smaller coupling. Their difference divided by $\log 2$
approaches $1/\pi$. [Output](square.txt). The proof
uses the uniform estimates, independently of this
finite check.

[Detuning the exchange](DETUNING.md) gives the energy and
concentration of the staggered block average for the whole
window $h=\tau p^2\log(1/p)$ at fixed $\tau$. Its limiting
absolute value stays positive at every finite detuning.

[Temperature on the same scale](THERMAL.md) gives the
limiting free energy, entropy and loss of the staggered
response across a curve in the scaled variables.

[Physical spin intervals](INTERVAL.md) converge locally
to an equal mixture of two explicit free states. The
entropy divided by $\log\ell$ tends to $1/3$ at $\tau=0$
and $1/6$ at fixed $\tau\ne0$ in stated moving windows.
For invariant ground states the [stronger occupation bound](SAMPLE.md)
extends the cancellation window to $1\ll\ell\ll\log(1/|g|)$.
The [uniform crossover formula](CROSSOVER.md) gives coefficients
$(1+a)/6$ when $|\tau|=\ell^{-a}$ for $0\le a\le1$.
[Sharpening the sign control](DEFICIT.md) and resolving
the quadratic energy scale [includes the endpoint](ENDPOINT.md)
$\ell\asymp\log(1/|g|)$ in both conclusions. A [quantitative
trial](TRIAL.md) and [second energy bound](PRECISION.md)
extend the [entropy formula](LONGER.md) further to
$1\ll\ell\ll\log^{5/4}(1/|g|)$.

[Uniformity for large detuning](OUTER.md) improves (8)
and gives entropy coefficient $1/3$ on
$1\ll\ell\ll |g|^{-1/2}$ for the two-term $XY+gZZ$ chain.

[The second energy coefficient](SECOND.md) sharpens
the error to $o(g^2)$ for $h\to0$ and convergent scaled
detuning, including infinite limits. The [closed integrals](COEFFICIENTS.md)
give $-0.249147033597\,g^2$ after the cusp for $XY+gZZ$
and $-0.187158860022\,g^2$ after the log on $h=0$
(numerical coefficients).

The [saturated low-mode square](SCALE.md) extends
staggered concentration to every bounded multiple
of $1/p$ for invariant states within $o(p^2)$ in
energy density at finite scaled detuning. It rules
out any persistent structure weight at nonzero
finite scaled displacements from $\pi$.

The [active scaling state](MASS.md) is a mixture
of two opposite-mass Majorana vacua in equal-time
wave packets at momentum scale $p$. The active
excitation density has leading coefficient
$d_*(t)/(2\pi)$ relative to the uniform vacuum.

The [real-time theorem](DYNAMICS.md) gives all
fixed multitime packet moments at times of order
$1/p$ in stationary states under the same scaling.
The active spectral branch is
$4\sqrt{x^2+d_*(t)^2}$ in units of $p$.

For ground states the [local response proof](RESPONSE.md)
computes the active bond in the spectral window
below $p/\log(1/p)$, including when multiplied by
any fixed local slow operator.

The [slow dynamics](SLOW.md) of physical $YX$
bonds and all fixed slow polynomials converges
at times of order $1/(p^2\log(1/p))$ to the same
two alternating free Majorana chains that enter
the energy. This holds for products at several
times in invariant thermodynamic ground states.

In particular the [positive spin gap](SPECTRUM.md)
is $o(g^2\log(1/|g|))$ at cancellation. A single
physical $YX$ bond witnesses arbitrarily low
positive scaled energies there. The [packet estimate](PACKETS.md)
and a [two-vector spectral test](GAP.md) sharpen this to
$O(g^2+|h|)$ for the physical positive gap, in particular
$O(g^2)$ at cancellation. The [two-bond response](GRADIENT.md),
[cubic cancellation](CUBIC.md) and [overlap estimate](OVERLAP.md)
give a [projected generator](GENERATOR.md) on the quadratic
scale. In particular the positive spin gap is $o(g^2)$
whenever $h=o(g^2)$. A [uniform Wick estimate](GRAM.md)
gives the [quantitative bound](RATE.md)
$O(g^2/\log^{1/4}(1/|g|)+|h|)$.

On the [thermal scale](GIBBS.md) the fixed
physical marginal converges to the active vacuum
times the slow Gibbs mixture. The slow bond
algebra admits growing intervals, also on the
critical curve.

The [thermal second coefficient](FREE.md) is
uniform on compact sets of positive scaled
temperature including the limiting critical
curve. At cancellation it has an explicit
one-sided logarithmic term.

[Both real-time limits](THERMAL_TIME.md) hold
through the thermal scaling curve for equilibrium
states. At cancellation above the curve, the slow
dynamics freezes on the indicated scale.

At distances $1\ll R\ll\log^{5/4}(1/|g|)$ by [the rate estimate](RATE.md)
and times of order $R/\gamma$ the [continuum packet
limit](CONTINUUM.md) gives two equally weighted free
Majorana vacua with dispersion $4\sqrt{m^2+16 k^2/\pi^4}$
when $hR/\gamma\to m$, $\gamma=g^2\log(1/|g|)$. The same sign persists at all
measurement times.

The [energy bandwidth estimate](BANDWIDTH.md) controls
the response in operator norm for every bounded-degree
slow polynomial on polynomially growing supports.
Keeping the excitation phase in the double time average
permits a slow spectral cutoff of order the reciprocal
averaging time.

The [separate creation and annihilation estimates](BALANCED.md)
use decaying evolution on the pure terms and a sharper
Gram bound on the mixed ones in the measured state.

The [resolvent estimate](RESOLVENT.md) bounds the
measured slow excitation density by the squared
sign error plus $O((1+\log\lambda)^2/\lambda^2)$.

[Comparing the energy cutoffs](CUTOFFS.md) now bounds
that sign error by $O((1+\log\lambda)/\lambda)$,
with $\lambda=\log(1/p)$. The physical qubit entropy
formula holds for $1\ll\ell\ll\lambda^2/(1+\log\lambda)^2$.
The error in the second energy coefficient is
$O((1+\log\lambda)^2/\lambda)$.

A [bounded primitive](PRIMITIVE.md) of the pure fields
saves a logarithm in the projected cubic estimate.

The [stronger generator estimate](NEAR_SQUARE.md) gives
a positive spin-gap upper bound $O(g^2(1+\log\lambda)/\lambda+|h|)$
and the continuum limit through $1\ll R\ll\lambda^2/(1+\log\lambda)$.

[Centring the physical bond](CENTRED.md) at the two
reference means bounds the energy coefficient error
by $O(\sqrt{d_N}+1/\lambda)$, with $d_N$ the measured
slow excitation density.

The [centred response calculation](FLUCTUATIONS.md)
gives a square-sum bound for the fluctuation kernel
on a linear packet or pure cubic.

[Integrating the centred response](INTEGRATED.md)
removes the logarithmic losses in the derivative
replacement on the incoming vector and in the
projected cubic up to the density and sign errors.

A [moment bound](MOMENT.md) resolves the width of the
staggered peak below the active momentum scale. It uses
a compression to commuting block observables.

The [discrete sign comparison](BEYOND.md) extends the
two-peak staggered order to $1\ll R\ll\log(1/p)/p$ in
invariant ground states with bounded scaled detuning.

The [joint energy and momentum bound](CENTRAL_PEAK.md)
puts the two-peak weight of the physical bond within
$O(p/\lambda)$ of momentum $\pi$ and $O(p^3/\lambda^2)$
of zero energy, up to any fixed loss. This includes
static weight and gives a positive even gap upper bound
on that scale for a unique even ground vector.
