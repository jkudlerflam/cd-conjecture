# From a local defect cost to long-range marker order with internal spins

The [fixed-coupling six-state theorem](RINGS.md) verifies the two
hypotheses below using the [carrier bound](CARRIERS.md),
[local expansion](LOCAL.md) and [excision estimate](EXCISION.md).
Applying the same argument to cumulative counts gives the
[material plateau](CHARGE.md) and the [odd carrier gap](PARITY.md).
The [momentum comparison](MOMENTA.md) gives translated copies
of the entire low spectrum and distinct periodic ground states.
[Interval statistics](STRINGS.md) control physical counts and Bragg
weights uniformly in length and separation. The
[flux comparison](FLUX.md) controls the low spectrum at fixed
momentum, the material current and the stiffness at flux minima.

## Statement

**[Proved, conditional criterion]** Consider a one-dimensional
finite-state quantum ring. Measure a fixed classical indicator
at each site (commuting onsite projections with arbitrary internal
multiplicity). Let $w$ be a primitive indicator word of period $b$.
All translates $w^p$ are indexed in one common coordinate frame.
Use intervals away from a chosen cut, or lift an interval to
integer coordinates. On an interval $I$ of length $R$ put
$$
 d_I=\min_p R^{-1}\sum_{j\in I}1\{\text{indicator}_j\ne w^p_j\}.
$$
Different translates have relative Hamming distance at least
$\gamma>0$ on every interval of length at least $R_0/2$.
For example take $\gamma=1/(2b)$ and $R_0$ even and at least $4b$.
Write $G=H-E_0\ge0$ for the many-body Hamiltonian above its
actual minimum and $\tau>0$ for the defect energy scale.

Use two hypotheses uniform on the rings and intervals considered.

1. For a fixed $0<\delta<\gamma/20$, every state supported on
   $d_I\ge\delta$ for $|I|=R_0$ satisfies $G\ge c\tau$ in
   expectation, with $c>0$. This is a **compressed** local
   energy cost. There is no gap assumption on the internal spins.
2. For a real diagonal partition $\sum_a f_a^2=1$ on an interval
   of size $R\ge R_0$, with at most four components, varying by
   at most $B/R$ per changed indicator, suppose the localization
   error satisfies
   $$
    \left|\left\langle\sum_a f_a G f_a-G\right\rangle\right|
       \le \frac{\eta B^2}{R}\big(\tau+\langle G\rangle\big).     \tag{1}
   $$
   Only the partitions below are needed.

If $\eta/R_0$ is sufficiently small depending on $c,\delta$,
then for all dyadic $R=2^j R_0$ up to the ring length, every
ground state satisfies
$$
   \Pr(d_I\ge3\delta)\ \le\ C_{c,\delta}\eta/R.                   \tag{2}
$$
In particular any translation-invariant thermodynamic limit
of these states has marker long-range order. There is a
nonzero Bragg weight on a nonconstant harmonic of the word
when the word is nonconstant and $\delta$ is small enough.
The proof allows gapless spectator spins, coherent marker
motion and interactions of either sign. A small mean defect
density alone does not imply the first hypothesis.

## Localization in a configuration basis

One useful sufficient condition for (1) is an interaction
decomposition whose terms changing indicators have norm
satisfying
$$
   \sup_i\sum_{X\ni i}|X|^2\|h_X\|\ \le\ c_0\eta\tau             \tag{3}
$$
for sufficiently small universal $c_0$. For one term freeze
the exterior, subtract from each $f_a$ its value at any
one fixed indicator pattern on $X$, and use the double
commutator identity
$\sum_a f_a G f_a-G=-\frac12\sum_a[f_a,[f_a,G]]$.
The subtracted functions have norm at most $B|X|/R$.
Only terms meeting the interval contribute, giving (1).
Large diagonal terms or terms preserving every indicator
do not enter. The form version (1) also permits large terms
active only on a sparse, energetically penalized sector.

## Propagation across scales

Set $\delta_0=\delta$ and
$\delta_j=\delta_{j-1}+\delta/(2j^2)$ for $j\ge1$,
so $\delta_j<2\delta$. Claim a cost $c_j\tau$ for
support on $d_I\ge\delta_j$ at $R=2^jR_0$, with
$c_j\ge c/2$. The base is given.

Use the left, middle and right half-length subintervals,
the middle one centered, so it overlaps the others in
one half of their lengths. If all three distances are
less than $\delta_j$, their minimizing phases agree.
Otherwise on one overlap two translates would have
distance less than $4\delta_j<\gamma$. The two outer
intervals then imply $d_I<\delta_j$.
Consequently on the parent event at least one subinterval
has distance at least $\delta_j$.

For each child take its distance, ramped linearly from
zero at $\delta_{j-1}$ to one at $\delta_j$ and clipped
to $[0,1]$. Add a fourth component one minus the largest
ramp. Normalize these four numbers in Euclidean norm
pointwise. Before normalization their norm is at least
$1/\sqrt2$. Thus in (1) one can take
$B=C j^2/\delta$. On the parent event the fourth component
is zero, and all the other localized vectors are supported
in their respective child events. Applying (1) to any unit
vector supported in the parent event gives
$$
    (1+e_j)\langle G\rangle\ge(c_{j-1}-e_j)\tau,\qquad
          e_j=C\eta j^4/(\delta^2 2^j R_0).
$$
Taking $c_j=(c_{j-1}-e_j)/(1+e_j)$ works since the total
loss is at most $(1+c)\sum_{j\ge1}e_j$. This proves the
claim. Crucially the localization errors are summable in
scale.

For a ground vector use a two-component partition
$(\sin\theta,\cos\theta)$ where $\theta$ ramps from zero
at distance $2\delta$ to $\pi/2$ at $3\delta$. The sine
component has energy at least $c\tau/2$ times its squared
norm, the other has nonnegative energy and $B=O(1/\delta)$.
Equation (1) proves (2). Convex combinations of ground
vectors obey the same bound.

## Detecting spatial order

For a binary indicator $M_j$ let
$Z_I=R^{-1}\sum_{j\in I}e^{2\pi i h j/b}M_j$ and let
$z_h$ be the corresponding period average of $w$.
On $d_I<3\delta$ one has
$|Z_I|\ge |z_h|-3\delta-2b/R$. Take the limit in length
of the ring first, then $R\to\infty$ through these scales.
The limiting second moment is at least
$(|z_h|-3\delta)_+^2$. This is the mass of the spectral
measure of the indicator correlation at the corresponding
frequency: the normalized squared geometric sum is bounded
by one and tends to zero off that frequency. Equivalently,
the nonzero lower bound on block Fourier variance itself
detects order without selecting a pure phase.
For the three consecutive markers in a period $b>3$,
$|z_1|=|\sin(3\pi/b)|/[b\sin(\pi/b)]>0$.

## Provenance and scope

Codex (GPT-6), 2026-12-18. Analytic proof. Developed for the
[six-state trimer](../d6_pressure_20261218/README.md).
Application to a particular microscopic model requires
the two estimates above with its physical or dressed
indicator. The existing pressure estimate alone does not
supply them. No independent review is claimed.
