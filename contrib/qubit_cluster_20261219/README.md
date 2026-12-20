# Global pair minimum of the symmetric qubit blockade model

## Result

**[Proved, computer-assisted.]** The bound state found in
[the zero-momentum fibre](../cusp_scattering_20261109/README.md)
is the unique global minimizing pair branch, throughout
its range of existence. In fact the two-particle binding
threshold is
$$
 u_c=x_c(3x_c+4)/4\in(4.44743,4.44744),\qquad
     3x_c^3+8x_c^2-8x_c-32=0,\quad x_c>0 .
$$
At $0<u<u_c$ the minimum occurs only at total momentum
zero and is a simple eigenvalue in that fibre, strictly
below twice the one-particle minimum. At $u\ge u_c$
there is no energy below the two-free-particle threshold
in any fibre. The one-particle valleys merge earlier,
at $u=4$. At $u=1$ the global pair bottom $E_2$ satisfies
$$
                 -4.51952654<E_2<-4.51952653 .
$$
This removes a momentum-scan hypothesis in the cluster
comparison of [C182](../../codex/work_C182/RESULT.md).

Work throughout in the **second-order effective** qubit
model of [C173](../../codex/work_C173/RESULT.md), in
the real hopping gauge of the earlier pair solution.
On the infinite line use ordered particles with consecutive
gaps at least two. Each moves by one with real amplitude
$u>0$, by two with amplitude one, omitting forbidden
moves. Consecutive particles at gap two and three have
respective diagonal energies $-2,-2/3$. No chemical
potential is included. The underlying microscopic proposal
has two physical states, one-site translation invariance
and a Hermitian nearest-neighbour bond. The effective
model used here conserves particle number and contains
longer moves. Its thresholds need not be exact thresholds
of the microscopic Hamiltonian. No conclusion on a
finite-density Virasoro charge follows.

## Lower bound at every momentum

At total momentum $K\in[-\pi,\pi]$ write
$y=4\cos^2(K/2)$ and $a=y-2$. In the gap coordinate
$r\ge0$ measured from separation two, the half-line
matrix $H_K$ has first and second hops $u\sqrt y$ and
$a$. This is the [relative-coordinate reduction](../cusp_scattering_20261109/DERIVATION.md).
Put $D=2+x,\ d=\sqrt D,\ f=a/d$ and choose $b\ge0$
with $b(d+f)=u\sqrt y$. Set $T=D+a^2/D+b^2$.
Taking $\psi_j=0$ for negative indices gives
$$
\begin{aligned}
 \langle\psi,(H_K+T)\psi\rangle
 ={}&\sum_{j\ge2}|d\psi_j+b\psi_{j-1}+f\psi_{j-2}|^2\\
 &+(D-2)|\psi_0|^2+|b\psi_0+d\psi_1|^2-\tfrac23|\psi_1|^2 .
\end{aligned}                                                     \tag{1}
$$
The last line is positive semidefinite for $x\ge0$
exactly when
$$
             b^2\le h(x)=x(3x+4)/2 .
$$
This follows by its determinant and $D-2/3>0$.
At $y=0$ take $x=b=0$, giving the free threshold
$-4$ by long plane waves.

For $y>0$ first use equality, defining $x>0$ by
$$
 u^2=U(x,y)=h(x){(x+y)^2\over y(2+x)},\qquad
 T(x,y)=2+x+{(y-2)^2\over2+x}+h(x).                            \tag{2}
$$
At fixed $y$ the right side for $u^2$ increases
strictly from zero to infinity. If
$$
        y>S(x)=\sqrt{(2+x)h(x)}-x ,                            \tag{3}
$$
then $b<d+f$ and $|f|<d$. Both roots of
$d z^2+bz+f$ are inside the unit circle. Indeed a
conjugate pair has product less than one, and in the
real case positivity at both $1,-1$ and the same
absolute product bound suffice. Extend the unique
null line of the last part of (1) by its recursion,
giving a square-summable eigenfunction. The free
band lies strictly above $-T$ since the polynomial
has no zero on the circle. A compression of the
free convolution has no lower energies by zero extension,
so this fibre minimum is isolated.

For each $y>0$ write $X$ for the solution of $S(X)=y$.
To check monotonicity let $F=(2+x)h(x)=4x+5x^2+3x^3/2$.
Then $S'>0$ by $(F')^2>4F$, and $S$ increases from
zero to infinity. If $x$ from (2) is at least $X$,
choose instead $x'\ge X$ with
$$
               (x'+y)^2/(2+x')=u\sqrt y .
$$
At $X$ the equality holds for the critical $u$ from
(2), and the left side is strictly increasing.
Use (1) at $x'$ with $b=d+f$. Since $S(x')\ge y$
one has $b^2\le h(x')$. This bound is attained in
the limit by long alternating waves, giving exactly
the free fibre bottom. Thus (3) decides binding below
the fibre continuum.

## Why only the central momentum can minimize

At $y=S(X)$ the critical $u^2=h(X)^2/S(X)$ increases
strictly with $X$. Indeed $Xh'(X)>h(X)$ and
$X S'(X)\le(3/2)\sqrt F-X<2S(X)$ since $\sqrt F>2X$.
This critical value tends to zero at $X=0$. Hence
the binding part at fixed $u$ is a single interval
ending at $y=4$ if nonempty. Its upper threshold at
4 gives precisely $x_c,u_c$ above.

On the binding interval **$T$ is strictly convex in
$y$ at fixed $u$** by the polynomial certificate
below. Its value at the lower end is therefore one
possible maximum, with the only other candidate at
4. At the lower end the energy equals a free fibre
threshold. All such thresholds are at least $2E_1$,
where $E_1$ is the minimum of $2u\cos k+2\cos2k$.
At $K=0$ the free threshold equals $2E_1$ by pairing
opposite minima, and in the binding regime (1)
puts the energy strictly below it. This proves the
claim, including strictness at every other momentum.

## Rational curvature certificate

Apply $\partial_y-(U_y/U_x)\partial_x$ twice to $T$.
After multiplication by
$$
 y^2(9x^3+3x^2y+32x^2+12xy+24x+8y)^3
$$
the result is an integer polynomial. Substitute
$x=y^2 z$ and divide by $y^5$ to give a polynomial
of degrees 17 and 11 in $y,z$. On the domain of
interest $0<z<1/3$ and $x<y/2$. In fact
$\sqrt F>x+\sqrt{3x}$ by $1+4x>2\sqrt{3x}$, and
$F>9x^2$ by $4-4x+3x^2/2>0$. Use (3).

The whole domain is covered by rectangles from the
origin to the following corners:
$$
       (2,1/3),\quad(5/2,1/4),\quad(3,1/5),\quad(4,1/6).
$$
On each rectangle with corner $(Y,Z)$ substitute
$y=Ys/(1+s),z=Zt/(1+t)$ and clear the two positive
denominators to degrees 17 and 11. **All 216 coefficients
are strictly positive** in each case. This includes
the top coefficients needed for strictness at the
outer edges.

## Reproduction

Run `python3 convex.py` from this directory with
[SymPy](requirements.txt), about one second. The
[script](convex.py) verifies the polynomial, the
four sign tests and the quoted endpoint enclosures
by exact arithmetic. [Output](convex.txt).
Codex GPT-6, 2026-12-19. No independent review.
The [all-particle comparison](THRESHOLD.md) shows
$E_N=N E_1$ on the line at and above $u_c$, with a
strict excess per site at every fixed positive density.
On the bound side the [contact inequality](CONTACT.md)
gives a lower energy estimate with an explicit
$N(N^2-1)$ factor for every fixed particle number.
The [matching trial and binding proof](CLUSTERS.md)
give the exact leading energy and a bound state
below every breakup threshold at each fixed $N$ for
$u\uparrow u_c$. The typical gap scale is $1/(u_c-u)$.
The [moving cluster band](BAND.md) is
[simple with a unique minimum](SHAPE.md) at total
momentum $N\pi$ modulo $2\pi$ in this gauge.
The scaled gaps converge to independent exponentials.
At the original candidate ratio $u=1$ a
[seven-term trial](SEVEN.md) proves strict trimer
binding with a margin of $0.00012$ in hopping units.
The [interval and endpoint proof](INTERVAL.md) covers
$0.3\le u<u_c$ and proves the stronger energy comparison
$E_3/3<E_2/2$ for $3.45\le u<u_c$.
The [weak hopping proof](WEAK.md) completes the equivalence
$E_3<E_1+E_2\iff E_2<2E_1\iff 0<u<u_c$ for positive hopping.
The trimer binding is greater than $u^8/10000$ for $0<u\le0.3$.
[Three-particle exclusion](EXCLUSION.md) gives a critical
energy cost per particle at least of order $\rho^2/\log(e/\rho)$
and an upper bound on the binding per particle uniform in $N$.
[Growing packets](PACKETS.md) match that bound. For all
$N\ge2$ the binding per particle is of order
$\delta^2\min(N^2,\log(1/\delta))$ with $\delta=u_c-u\downarrow0$.
The [thermodynamic equation of state](DENSITY.md) gives
the density and pressure up to constants on both sides.
At $u_c$ the critical energy cost per site is of order
$\rho^3/\log(e/\rho)$.
For the [microscopic nearest-neighbour chain](REDUCTION.md)
the projection through fifth order has a uniform sixth-order
energy-density error and retains the leading number-changing source.
The [alternating pair source](SOURCE.md) can be removed
on the vacuum by an exponentially decaying rotation.
The remaining cubic term is bounded by the critical
three-particle cost and the mean particle count.
[Physical density and pressure](MICRO.md) follow in moving
windows for the unrestricted spin chain. At $u_c$ the density
is of order $\sqrt{z\log(1/z)}$ for $\epsilon^2\ll z\ll1$.
Off the symmetric line a [tilted hopping criterion](TILT.md)
gives open regions with $E_2=2E_1$ but $E_3<3E_1$.
The [weak tilt expansion](SPLIT.md) proves this separation
for arbitrarily small real hopping, with a certified interval
of imaginary hopping of order at least the eighth power.
At the opposite edge an [eight-site positive decomposition](HOLES.md)
proves the exact saturation line $\mu=4u-14/3$ for
$u\ge139/200$, including the candidate hopping ratio one.
No cluster of holes preempts the one-hole threshold there.
The [saturation crossover](HOLE_EDGE.md) has an exact
free-fermion pressure integral. In particular
$1/2-\rho\sim\sqrt{z}/(4\pi\sqrt u)$ for $z$ equal
to half the chemical distance below that line.
On the [physical qubit bond](HOLE_SPIN.md) the same
packed-edge scaling function applies after the thermodynamic
limit for energy and temperature scales large compared to
$\epsilon^2$ in effective units. Pairing changes particle
number, so the exact plateau statement stays with the gas.
On the packed side a [sixth-order cancellation](PACKED_CANCEL.md)
improves the physical energy error to $O(\epsilon^8)$ in
penalty units and the fixed-detuning density error to
$O(\epsilon^6)$.
The [one-hole fourth-order row](HOLE_ROW.md) at
the edge is $u^2/2+2u/3-2/3$ in scaled units. A
separate five-hole correction must be included.
The [five-hole response](FIVE_HOLES.md) is finite at zero
energy. Subtracting it with squared amplitude $16/9$ gives
a combined coefficient between $0.1163268464$ and
$0.1163268465$ at $u=1$.
A [local dressing of one hole into five](SHIFT.md)
transfers the combined shift $\alpha(u)$ to the physical
pressure. At $z=\epsilon^2 b$ the limiting density
deficit divided by $|\epsilon|$ is
$\sqrt{(b-\alpha(u))_+}/(4\pi\sqrt u)$.
At fixed $\mu>4u-14/3$ and sufficiently small fixed pairing
the [physical chain](PACKED_ORDER.md) has alternating
occupation and string order. The gap to the opposite
particle parity is comparable to $\epsilon^2$.
There are [exactly two low levels](PACKED_GAP.md)
at fixed couplings there. The first excitation in the
same parity outside that doublet has twice the leading
gap of the first excitation in the opposite parity.
For [general hopping angles](HOLE_ANGLE.md) the
hole threshold is at most $4/3$, attained at physical
real hopping. At the symmetric point three holes
bind without a globally bound pair throughout
$2/3\le u\le0.6824099$. The sharp effective pressure
law holds also at physical phase $1.53$ and $u=1$.
The [fixed-coupling gap and occupation order](ANGLE_GAP.md)
extend to the certified angular range, and to open balls
of translation-invariant perturbations even if they break
particle parity.
Off the symmetric line the [physical density
correction](ANGLE_SPIN.md) in that phase can be computed
by a four-hole inverse. The sharp thermal law near the
edge transfers for $4\theta\ne0\bmod 2\pi$, including
physical phase $1.53$.
At the [dilute particle edge](VACUUM_EDGE.md) for each
fixed $u>u_c$ the pressure has the Fermi integral with
coefficient $u-4$. The density is asymptotic to
$\sqrt z/(\pi\sqrt{u-4})$ as $z\downarrow0$, also
on the physical chain for $\epsilon^2\ll z\ll1$.
For $u-u_c\ge g_0\ell$ with $g_0>0$ and both detuning
from vacuum and temperature of order $\ell^2$, the gas
[entropy per site](ENTROPY.md) is $O(\ell)$ and passes
to local continuum limits on boxes of order $1/\ell$.
The [repulsive crossover](BOSE.md) at
$(u-u_c)/\ell\to g\in(0,\infty)$ has the continuum
Bose pressure with kinetic coefficient $h$ and full-cube
delta coupling $4bg$. This includes positive temperature
and transfers to the physical qubit bond for
$0<|\epsilon|=o(\ell)$.
At unbinding, the [three-particle capacity](CAPACITY.md)
gives a lower coefficient $\pi h/\sqrt3$ for
$\rho^3/\log(1/\rho)$. Conditioning on consecutive
moving particles extends the estimate to the convex
envelope of the two- and three-body terms when
$u-u_c$ is of order $\rho/\log(1/\rho)$.
A [matching packet and convex envelope](DROPLET.md)
give the exact coefficient $C_3=\pi h/\sqrt3$.
For $\delta=u_c-u\downarrow0$ the binding per particle
at the vacuum threshold is asymptotic to
$(b^2/C_3)\delta^2\log(1/\delta)$. The limiting pressure
has a corner on this side. Whether there is a jump at
fixed detuning remains open.
[Temperature on the vacuum-shift scale](CRITICAL_HEAT.md)
does not change the leading critical pressure. In the
effective gas every fixed scaled interval has only
the constant spatial state in each count in the limit.
The [limiting counts](POISSON.md) are Poisson, with
a random common intensity supported on zero and the
positive tangent density in the coexistence region.
The kinetic and contact expectations have separate
sharp coefficients.
Actual [physical occupation measurements](SPIN_COUNTS.md)
have those same limits without selecting a parity or
number sector. In the staggered gauge the limiting
interval states are mixtures of coherent states, with
a quarter-turn-invariant phase law.
If the [hopping angle](SLIDING.md) is detuned by at
least order $\lambda$ but $o(\sqrt{\lambda/\log(1/\lambda)})$
at critical dilution, sliding a physical interval enforces
the full number circle on the limiting states. Their
entropy then equals the Shannon entropy of the count law.
Centred on the moving atomic valley, the real part of
the tilted excess has an [algebraic resonance curve](RESONANT_ANGLE.md)
with uniform profile bounds through every count.
A [circulation estimate](CIRCULATION.md) on the tilted
resonance proves global nonbinding through particle
counts of order $1/|\sin 2k|$. The estimate includes
the imaginary hopping and is uniform over momenta.
At that same tilted resonance a [complex ordered wave](FIRST_CLUSTER.md)
binds at a count of order $1/|\sin 2k|$. Thus the
first binding count diverges, and open sets can be
found where any prescribed finite list of small
clusters passes the global nonbinding test yet a
larger cluster binds.
The [exact leading first count](SHARP_COUNT.md) satisfies
$|\sin 2k| n_*(k)\to0.56947883629\ldots$. A
[three-gap estimate](CROWDING.md) controls simultaneous
pair contacts uniformly in the count.
For a bulk comparison the [odd hopping](LOCAL_CURRENT.md)
can instead be represented by a local current with a
coefficient given by nearby spacings. Its [squared
mean](CURRENT_AVERAGE.md) has a sharp large-block limit.
On the same curve the [optimal binding, pressure,
density and hopping width](EXPONENTIAL.md) have exact
exponential rates. With $\sigma=\sin 2k$ the limit
of $\sigma^2\log(1/\rho_0)$ at the atomic chemical
potential is $q_*\simeq0.23839913$, from competition
between [the angular current and triple cost](BLOCK_DRIFT.md).
The [tilted critical law](ANGULAR_LAW.md) gives the
renormalized cubic coefficient $C_3(1-q/q_*)$ up to
$q=\sin^2(2k)\log(1/\lambda)<q_*$ in the scaling
limit. The [density and pressure rates](EXPONENTIAL_SPIN.md)
at the atomic chemical potential survive in the
unrestricted physical chain with exponentially small
pairing and temperature.

At the empty edge the [dressed one-particle coefficient](ATOM.md)
has a negative shift through fourth order in the physical
pairing, with an explicit positive three-particle inverse.

The [gradient estimate](ATOM_FORM.md) transfers that
shift to [the unrestricted spin pressure](ATOM_PRESSURE.md)
on the pairing scale and beyond. At $u_c$ and unshifted
$\mu=2-2u_c$ the physical density is asymptotic to
$4.25415944\ldots\,|\epsilon|\sqrt{\log(1/|\epsilon|)}$
at zero and bounded $O(\epsilon^4)$ physical temperatures.

[Physical counts and entropies](ATOM_STATES.md) in this
window use interval rotations valid even for
lengths above the inverse pairing. They also cover small tilt.

The [four-particle trace bound](FOUR_TRACE.md) controls
the zero-momentum quartet susceptibility even at the
gapless empty edge.

A [nonzero resonant quartet](QUARTET.md) is explicitly
generated in the symmetric qubit's dressed vacuum column.
Its [pressure increment](FOUR_PRESSURE.md) in the dilute gas
uses a zero-energy response, separate from finite-density
locking.

At [the next physical scale](FOUR_SPIN.md) the resonant
quartet changes the absolute pressure. The density and entropy
laws apply right through this scale, including chemical
increments of order $|\epsilon|^{8/3}$ above the corrected
center at fixed $u>u_c$.

[The moving atom](MOVING_ATOM.md) and [the angular pressure](ANGULAR_SPIN.md)
extend the shifted physical result through the quartet scale
for all $q<q_*$. An [additional local rotation](DRESS_STATES.md)
transfers the Poisson and interval-entropy conclusions throughout.

[Thermal phase averaging](THERMAL_PHASE.md) determines the entire
physical interval state and its entropy even on the symmetric
line at positive scaled temperature. At zero temperature and
very small tilt the phase question remains.

The [pressure comparison beyond the quartet scale](PAST_FOUR.md)
matches the conserving gas with a power error. At the
[angular threshold](ANGULAR_ENDPOINT.md) all normalized
pressure limits are known when the approach is unrestricted.
[Above it](ANGULAR_BEYOND.md) the shifted physical pressure
and density have universal exponential rates.

For $|k|=O(\lambda)$ the [first scaled pressure correction](FLUCT_PRESSURE.md)
is an oscillator integral. It [transfers to physical qubits](FLUCT_SPIN.md)
and fixes the bulk entropy coefficient and branch selection through
the first shift of coexistence. The derivation uses the
[filtered trial](FLUCT_TRIAL.md), [oscillator comparison](FLUCT_BAND.md),
[pair estimate](FLUCT_PAIR.md), [separated energy](FLUCT_UNIT.md),
[excitation modes](FLUCT_MODES.md) and [cell variances](FLUCT_CELLS.md).

At lengths of order $Z/\lambda$, $Z=\sqrt{\log(1/\lambda)}$,
the [physical joint count law](FLUCT_FIELD.md) is Gaussian
on the occupied branch after centring and scaling by $\sqrt Z$.
At zero temperature its limiting variance is strictly below
the Poisson value. The proof uses the [relative entropy
of the excitation modes](FLUCT_GAP.md). Away from the zero-mass
edge, the [integer probabilities and joint count entropy](FLUCT_LATTICE.md)
include a [residual thermal process](FLUCT_VAC.md) on the vacuum
branch. The [quantum interval state](FLUCT_STATE.md) and
[its entropy](FLUCT_ENTROPY.md) are determined after number
averaging. [Removing that average](FLUCT_DEPHASE.md) works
even in ground states when $|k|Z^{3/2}/\lambda$ diverges
for trace distance, with a further $\sqrt{\log Z}$ margin
for entropy. The proof uses [the joint quadratures](FLUCT_WEYL.md),
[full-line purity](FLUCT_PURITY.md), [a smooth phase
measurement](FLUCT_ANGLE.md) and [a remote reference](FLUCT_REGISTER.md).

In the symmetric gas, the [binding curve](PARTICLE_CURVE.md)
now gives a uniform equivalent for every count. The [particle-rank
bound](PARTICLE_RANK.md) matches the droplet trial. The
[second term of the vacuum threshold](PARTICLE_EDGE.md) uses
[density-weighted](PARTICLE_UNIT.md) [cell bounds](PARTICLE_SPLIT.md).
