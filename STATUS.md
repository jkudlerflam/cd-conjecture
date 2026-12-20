# Where the c–d conjecture stands

Last updated 2026-12-19. This page lists only the main results and what is open. [REPORT.md](REPORT.md) is the chronological record, [UPDATES.md](UPDATES.md) keeps the dated announcements of each research round, and [STATUS_DETAIL.md](STATUS_DETAIL.md) is an earlier long version. The standard is theoretical physics (standard RG, controlled perturbation theory, calibrated numerics), and nothing has had independent human review. Conditional infrared predictions are not counted as established microscopic counterexamples.

Latorre and Sierra ([arXiv:2403.17242](https://arxiv.org/abs/2403.17242)) conjecture c ≤ d − 1 for translation-invariant nearest-neighbour chains on (ℂ^d)^⊗L whose low-energy spectrum is a unitary CFT.

## In short

1. At d = 2 there is a candidate counterexample, a family of explicit nearest-neighbour qubit chains that reads c ≈ 2 on open and infinite chains, with a mechanism and an effective model that give the same answer. At the phase-1.53 bond the one relevant operator that could lock a mode, the charge-four quartet, is detuned, and its coupling, measured there through the anomalous pair correlator, gives a locking length of at least 6900 sites against the 273 it would need. A second test, from pair exponents, agrees. So c = 2 holds there in the infrared at physics level, under stated assumptions (REPORT §9.224). On the symmetric line itself the quartet is resonant and probably locks beyond about 10⁴ sites.
2. At $d=5$ a [nearest-neighbour chain](contrib/d5_recorded_20261219/README.md) gives leading free $c_L=c_R=n/2$ for every even $n$, after unrestricted fixed-ring selection in an [explicit read window](contrib/d5_recorded_20261219/CUTOFF.md). Its [periodic order](contrib/d5_recorded_20261219/ORDER.md) survives at sufficiently separated fixed couplings. [Physical interval entropy](contrib/d5_recorded_20261219/MATCHING.md) has coefficient $n/6$ in a moving window. A [one-transition variant](contrib/d5_recorded_20261219/ALL_EVEN.md) gives $2n$ simple leading Majorana crossings without accidental integer momentum relations for almost all controls at every even $n$. The [fixed-coupling marker order and simultaneous spin limits](contrib/d5_recorded_20261219/MATCHED_VARIANT.md) apply with its original upper penalties and, by a [separate local cancellation proof](contrib/d5_recorded_20261219/ALTERNATING_LIMITS.md), with the 37-pair alternating bond. At $d=6$ a three-marker chain gives leading free $c=n/2$ for every even $n$ with marker order at sufficiently small fixed coupling. At $d=7$ a fixed-wall chain also selects the prescribed period at fixed couplings. A separate seven-state trimer has $n$ leading complex modes for every $n$ but mobile markers. Microscopic interacting central charges remain open.
3. A replacement bound, Σ_a c_a v_a ≤ π M log₂ d, holds in every solvable family and is proved in several classes, including the whole U(1) class and the zero-field XYZ chain at d = 2.

Current priority (set 2026-11-17): large c at d = 2, and unbounded c at the smallest fixed d, while tracking term counts, coefficient hierarchy and strength of evidence.

For the **d=2** symmetric second-order blockade gas,
[dimers and trimers](contrib/qubit_cluster_20261219/WEAK.md) bind exactly for
$0<u<u_c\simeq4.44743$. With $\delta=u_c-u\downarrow0$ the
[binding per particle](contrib/qubit_cluster_20261219/PACKETS.md) is of order
$\delta^2\min(N^2,\log(1/\delta))$ uniformly for $N\ge2$.
For $\delta=u_c-u\downarrow0$, $\Lambda=\log(1/\delta)$, the
[all-count binding curve](contrib/qubit_cluster_20261219/PARTICLE_CURVE.md)
gives half the optimal gain per particle at $N\simeq1.422\sqrt\Lambda$
and 90% at $N\simeq7.425\sqrt\Lambda$. The [vacuum threshold](contrib/qubit_cluster_20261219/PARTICLE_EDGE.md)
is known through the $\delta^2\sqrt\Lambda$ correction.
At $u_c$ the [energy per site above the atomic value](contrib/qubit_cluster_20261219/DROPLET.md)
is asymptotic to $C_3\rho^3/\log(1/\rho)$ with
$C_3=\pi(u_c-4)/\sqrt3$. The
[unrestricted microscopic chain](contrib/qubit_cluster_20261219/CRITICAL_HEAT.md)
has density asymptotic to $\sqrt{z\log(1/z)/(6C_3)}$
for $\epsilon^2\ll z\ll1$ and scaled temperature $O(z)$ at $u_c$,
with pairing ratio $\epsilon$ and scaled chemical excess $z$.
The [shifted empty-edge law](contrib/qubit_cluster_20261219/ATOM_PRESSURE.md)
also covers $z=0$. At $u_c$ the shift is
$-44.0622127996\ldots\epsilon^2$ and the zero-temperature density
is asymptotic to $4.25415944\ldots|\epsilon|\sqrt{\log(1/|\epsilon|)}$.
The [next pressure scale](contrib/qubit_cluster_20261219/FOUR_SPIN.md)
includes a [bounded quartet correction](contrib/qubit_cluster_20261219/QUARTET_BOUND.md)
which cancels from leading density increments. At positive scaled
temperature the [limiting interval state](contrib/qubit_cluster_20261219/THERMAL_PHASE.md)
is a number-diagonal Poisson mixture even at zero tilt. For
$|k|=O(\lambda)$ at the detuned edge, the
[growing-interval law](contrib/qubit_cluster_20261219/ROOT_COUNT.md)
gives Poisson counts in the positive phase away from the transition
and a vacuum and Poisson mixture near coexistence on $R/\lambda$
sites with $1\ll R\ll\sqrt B$, $B=\log(1/\lambda)$.
The physical interval entropy is
$H_2(a)+(a/2)\log(2\pi e_{\rm nat}pR)+o(1)$ with occupied weight
$a$ and scaled occupied density $p$, at positive limiting scaled
temperature or [for $\liminf |k|\sqrt B/\lambda>0$ even at zero
temperature](contrib/qubit_cluster_20261219/ROOT_PHASE.md). This is count entropy.
At the same small tilt the [first pressure correction](contrib/qubit_cluster_20261219/FLUCT_SPIN.md)
gives the bulk entropy at order $\lambda/\sqrt B$ and shifts the
attractive transition toward lower chemical potential by an explicit
order $1/\sqrt B$ in $w$. The old line selects the occupied branch.
On the occupied branch at zero limiting scaled temperature,
[physical interval entropy](contrib/qubit_cluster_20261219/FLUCT_LONG.md)
on $l Z/\lambda$ sites, $Z=\sqrt{\log(1/\lambda)}$, has coefficient
$1/3$ in $\log l$ after subtraction of $\tfrac12\log Z$.
Take $\lambda\to0$ first, then $l\to\infty$. This applies after
averaging over number phase or under the stated temperature or
tilt conditions, including suitable tilted ground states.
The [difference of two actual entropies](contrib/qubit_cluster_20261219/FLUCT_DIFFERENCE.md)
on $l Z/\lambda$ and $Z/\lambda$ sites has the same coefficient
**even at zero tilt and zero temperature**. A common angular
correction cancels. The [Rényi coefficients](contrib/qubit_cluster_20261219/FLUCT_RENYI.md)
at orders $1<r\le\infty$ are $(1+1/r)/6$ for number averaging
or under the stated stronger tilt or temperature hypotheses.
At the [angular threshold](contrib/qubit_cluster_20261219/ANGULAR_ENDPOINT.md) the
possible normalized pressures after subtraction fill
$[\sup_{p\ge0}(wp-2b\beta p^2),+\infty]$ as the approach varies.
The mode count at the candidate filling remains open.

At **d=2** on the [zero-field slow-Majorana line](contrib/qubit_slow_majorana_20261219/README.md)
$XY+(2g/\pi)YX+gZZ$, the thermodynamic ground energy density is
$-2/\pi-(4/\pi^3)g^2\log(1/|g|)+O(g^2)$. Staggered $YX$ block
averages have asymptotically maximal mean square on
[distances](contrib/qubit_slow_majorana_20261219/BEYOND.md)
$1\ll R\ll\log(1/|g|)/|g|$ in invariant ground states as $g\to0$. [Detuning the exchange](contrib/qubit_slow_majorana_20261219/DETUNING.md)
by $\tau g^2\log(1/|g|)$ gives an explicit [thermal scaling
function](contrib/qubit_slow_majorana_20261219/THERMAL.md).
The [physical interval entropy](contrib/qubit_slow_majorana_20261219/INTERVAL.md)
has logarithmic coefficient $1/3$ for $\tau=0$ and $1/6$ for
fixed $\tau\ne0$ in moving windows. The [ground-state crossover](contrib/qubit_slow_majorana_20261219/SQUARED_LOG.md)
covers $1\ll\ell\ll\lambda^2$ with
$\lambda=\log(1/|g|)$. In invariant ground states the
[active packets](contrib/qubit_slow_majorana_20261219/DYNAMICS.md)
and [slow bonds](contrib/qubit_slow_majorana_20261219/SLOW.md)
have free real-time scaling limits on distinct time scales.
The [positive spin gap](contrib/qubit_slow_majorana_20261219/SQUARED_LOG.md)
is $O(g^2/\lambda+|h|)$ for exchange detuning $h$.
For $1\ll R\ll\lambda^2$ and $hR/(g^2\lambda)\to m$,
the [slow continuum limit](contrib/qubit_slow_majorana_20261219/CONTINUUM.md)
puts positive even spin spectrum in every fixed open interval
above $8|m|$ in units of $g^2\lambda/R$ for sufficiently small $|g|$.
Order at fixed coupling and the infrared charge remain open.

At **d=3** a [nearest-neighbour static wall](contrib/d3_flat_wall_20261219/README.md)
selects every odd period from 841 through 1049 by varying a single
site price. At period 1029 the exact ground space has 512 free
logical qubits per cell. A [period-1379 point](contrib/d3_flat_wall_20261219/LARGE.md)
has 687 with finer coupling choices. This includes every sector at fixed finite
couplings on sufficiently long compatible rings. The bond has four
reversible pairs, with a narrow price window. [The sharp upper bound](contrib/d3_flat_wall_20261219/CAP.md)
for a quadratic qubit bulk with static walls is 687 free logical
qubits per selected gap. A [mobile period-five member](contrib/d3_flat_wall_20261219/MOVING.md)
couples the encoded qubits across cells at fourth order with leading
free $c_L=c_R=1$. [Wall order](contrib/d3_flat_wall_20261219/ORDER.md)
persists at sufficiently small fixed hopping. All four leading slopes
have [equal magnitude](contrib/d3_flat_wall_20261219/MATCHING.md),
with physical entropy coefficient $1/3$ in a simultaneous limit.
[Two wall exchanges](contrib/d3_flat_wall_20261219/EXCHANGE.md)
give the same count with the bulk exactly $XY$ and
[exact momentum independence](contrib/d3_flat_wall_20261219/RATIONAL.md)
at relative hop $1+2i$. A [different tuned period-five
bond](contrib/d3_six_20261219/README.md) reaches leading free
$c_L=c_R=3/2$ with unequal velocities. It adds a weak longitudinal
field and $XX$ coupling and adjusts $YX$ through fourth order.
[Physical wall order](contrib/d3_six_20261219/PHYSICAL.md)
holds at small fixed hopping, and the physical interval
entropy coefficient is $1/2$ for $1\ll\ell\ll1/t$.
A [fifth-order mass](contrib/d3_six_20261219/FIFTH_BOUNDS.md)
removes two thermal slopes in a lower moving window.
[Adjusting the same YX coefficient](contrib/d3_six_20261219/SIXTH.md)
through degree six keeps all six and extends the interval
coefficient to $\ell\ll t^{-11/5}$. With just the fifth adjustment
a [second crossover](contrib/d3_six_20261219/SIXTH_INTERVAL.md)
occurs at $T$ of order $t^6$ throughout the tuned interval.
At the [lower cubic boundary](contrib/d3_six_20261219/CUBIC_THERMAL.md)
the original bond has a thermal crossover at $T$ of order $t^{11/2}$.
The [physical interval entropy](contrib/d3_six_20261219/CUBIC_ENTROPY.md)
has slopes $1/3,2/3,1/3$ on successive moving length ranges.
The middle slope gives no fixed-hopping charge identification.
The [slow spectrum](contrib/d3_six_20261219/CUBIC_TORUS.md)
converges on aligned sequences to five copies of the compact
free boson energy list with first positive dimension $1/4$.
A growing charge remains open.

At **d=4** a [single attractive wall contact](contrib/d4_boundary_20261219/README.md)
selects exactly one carrier and any prescribed number of ordered
bits per cell at fixed couplings. An alternative [five-state
construction](contrib/d5_guard_20261219/README.md) uses the same
letter for a mobile carrier and for bound marker pairs at leading
order. A [four-state run construction](contrib/d4_long_marker_20261219/README.md)
selects arbitrary marker lengths with two carrier letters and
two free data letters at fixed couplings. The [one-sided
guarded version](contrib/d4_long_marker_20261219/FINITE.md)
has physical period $N+6$ at fixed finite couplings for
every $N$ with both reads active. An [equal two-sided
version](contrib/d4_long_marker_20261219/BOTH.md) selects
$N$ bits in successive limits. With [a signed release and scaled reads](contrib/d4_signed_release_20261219/PASSAGE.md)
the one-sided selector produces a diagonal interaction between
neighbouring tapes at sixth order, including a nonzero term
on $2n-2$ bits for every $n\ge3$. A [different release](contrib/d4_guard_rank_20261219/PAIR.md)
couples all $2n$ bits at fourth order, with [rank $n$](contrib/d4_guard_rank_20261219/FULL.md)
of the mixed bit responses and a [uniform local comparison](contrib/d4_guard_rank_20261219/UNIFORM.md)
at finite upper scales. For one free bit the [Ising limit](contrib/d4_guard_rank_20261219/ISING.md)
requires a delicate field cancellation. The large-$n$ infrared theory remains open.
A separate [four-state nearest-neighbor wall](contrib/d4_domain_reader_20261219/PAYLOAD.md)
selects every even tape length at leading order and now
couples its data through a full-rank quadratic Majorana transfer.
The nullity of the skew part controls gapless modes.
The [reflected walk](contrib/d4_domain_reader_20261219/MIRROR.md)
is generically gapped at every even length. With
[a signed wall](contrib/d4_domain_reader_20261219/ALL_GAPS.md) at large species
separation and weak read, the $n/2$ critical windows stay
disjoint at every positive wall gap. Each has leading
$c_L=c_R=1$. A growing nullity remains open.
With asymmetric hopping [four- and six-bit members](contrib/d4_crossings_20261219/README.md)
have certified leading free $c_L=c_R=2,3$. An
[eight-bit member with a group field](contrib/d4_crossings_20261219/README.md#eight-bits-and-leading-charge-four)
reaches **leading free $c_L=c_R=4>3$**, at finely specified
couplings and with the high and weak limits taken at fixed size.
[At fixed couplings](contrib/d4_crossings_20261219/ORDER.md)
these models have wall periods $n+4$, a positive incompatible-ring
cost and exponentially close low levels at momentum shifts
$2\pi/(n+4)$. The [thermal response](contrib/d4_crossings_20261219/MATCHING.md)
and [interval entropy](contrib/d4_crossings_20261219/ENTROPY.md)
match the spin reference in simultaneous limits. The eight-bit
point gives a $4/3$ logarithmic coefficient on physical intervals
in that window. A [ten-bit signed wall channel](contrib/d4_crossings_20261219/TEN.md)
reaches **leading free $c_L=c_R=5$** in period 14, with
very close tuning and a minimum normalized speed of order
$10^{-49}$. A [twelve-bit example](contrib/d4_crossings_20261219/TWELVE.md)
with an additional group field reaches **leading free $c_L=c_R=6$**
in period 16. Its minimum normalized speed is about
$2.62\times 10^{-72}$. [Both signed examples](contrib/d4_crossings_20261219/WALLS.md)
have wall order at sufficiently separated fixed couplings, with
positive incompatible-ring costs and exponentially accurate
momentum copies. Their [physical interval entropies](contrib/d4_crossings_20261219/TWO_LIMITS.md)
have logarithmic coefficients $5/3$ and $2$ in simultaneous
limits with the earlier spectator splitting. A [field-free
period-16 example](contrib/d4_crossings_20261219/ONE_TWELVE.md) also
reaches leading free charge six with a correlated axis and source
change. For $c_L=c_R=3,4,5,6$ the
[crossing angles](contrib/d4_speed_control_20261219/README.md) vary independently
up to the reflection and half-period identities.
[Explicit points](contrib/d4_speed_control_20261219/EXAMPLES.md) have speed ratios
below 1.00006. [One more data coefficient](contrib/d4_speed_control_20261219/SPLIT.md)
keeps the speed bounds with [all positive angles independent](contrib/d4_speed_control_20261219/INDEPENDENT.md).
[Shorter sources](contrib/d4_speed_control_20261219/SPARSE.md) need only 15
reversible pairs with the tie at six and eight bits, and 19
at ten and twelve. The [first shared momentum](contrib/d4_speed_control_20261219/METRIC.md)
of opposite parities occurs at $J^{-n/(n+2)+o(1)}$ for almost every
nearby split coefficient in the free reference.
A [one-speed circle spectrum](contrib/d4_speed_control_20261219/SPECTRUM.md)
including both spin parities and the Casimir shift holds in a
joint limit with size-dependent controls and vanishing velocity.
A growing count and the fixed-coupling conformal limits remain open.

A [26-bit four-state nearest-neighbour example](contrib/d4_bidirectional_20261219/THIRTEEN.md)
has **leading free $c_L=c_R=13$** with 29 reversible pairs.
Period 30 order holds at sufficiently separated fixed couplings.
Physical entropy on $30\ell$ sites is $(13/3+o(1))\log\ell$
in a moving window. One input has seven speeds within 0.12 percent
at scale $10^{-237}$. Another has a 135-digit common denominator.
A fixed-coupling CFT and unbounded growth at four states remain open.

A [four-state nearest-neighbour example](contrib/d4_bidirectional_20261219/TWELVE.md)
gives **leading free $c_L=c_R=12$** on 24 bits per 28 sites.
It uses 29 reversible pairs. Period 28 order holds at sufficiently
separated fixed couplings. The physical entropy on $28\ell$
sites is $(4+o(1))\log\ell$ in a moving window. The speeds are
of order $10^{-246}$ and one point uses a 144-digit denominator.
This is a finite member with a severe precision requirement.

A [four-state nearest-neighbour bond](contrib/d4_bidirectional_20261219/ELEVEN.md)
with a finite pin and two ordinary shifts gives **leading free
$c_L=c_R=11$** on 22 bits per 26 sites. Its fastest and slowest
absolute slopes differ by less than one part in ten million in
one example, at a speed scale of $10^{-195}$. Period 26 order
holds at sufficiently separated fixed couplings. The physical
entropy coefficient on $26\ell$ sites is $11/3$ in a moving
window.

The [twenty-bit member](contrib/d4_bidirectional_20261219/TEN.md)
gives leading free $c_L=c_R=10$ per 24 sites, with a 90-digit
common denominator in one example. Both ten and eleven use
[29 reversible pairs](contrib/d4_bidirectional_20261219/SHORTER.md) with one wall flip
and a spectator interaction only on the Y side. Its
wall order persists at sufficiently separated fixed couplings.
The physical interval entropy on $24\ell$ sites is
$(10/3+o(1))\log\ell$ for $1\ll\ell\ll\lambda^{-1/2}$ in the
stated moving window. The smallest speeds are of order $10^{-164}$.

The simpler [four-state two-route shift](contrib/d4_bidirectional_20261219/NINE.md)
reaches **leading free $c_L=c_R=9$** with nearest-neighbour
interactions and eighteen bits per twenty-two sites.
[Fourteen](contrib/d4_bidirectional_20261219/SEVEN.md) and
[sixteen](contrib/d4_bidirectional_20261219/EIGHT.md) bits give seven and eight.
A [19-pair bond](contrib/d4_bidirectional_20261219/NINETEEN.md) suffices with a
growing pin price. The constant-pin alternative uses 21 pairs.
Both need a hierarchy of scales and finely specified ratios. It gives
opposite movers at each crossing in the leading band.
[Period 22](contrib/d4_bidirectional_20261219/ORDER.md) persists at sufficiently
separated fixed couplings. The [physical entropy](contrib/d4_bidirectional_20261219/ENTROPY.md)
on $22\ell$ consecutive sites is $(3+o(1))\log\ell$ for
$1\ll\ell\ll\lambda^{-1/4}$ in the stated moving window.

On **six consecutive qubits**, a [five-state simulation](contrib/qubit_six_20261220/README.md)
gives unbounded leading free $c_L=c_R=n/2$ for even $n$
on compatible rings in ordered limits. The certified
neighbourhood of the alternating parent penalty suffices
for all these chains. Their [physical interval entropy](contrib/qubit_six_20261220/MATCHING.md)
has coefficient $n/6$ in growing windows. [Period $5(n+6)$](contrib/qubit_six_20261220/ORDER.md)
persists at separated fixed couplings with a five-qubit observable.
The cost is up to 315 reversible pairs,
44 diagonal positions and widely separated scales. The
nearest-neighbour qubit question remains open.

With **five consecutive sites**, a [three-state family](contrib/d3_range5_20261219/README.md)
has unbounded leading free $c_L=c_R=n/2$. Its trimer
leaves two walkers and one common record, all on physical
qutrits. The comparison includes all sectors on sufficiently
long fixed rings in ordered limits. [Physical marker order](contrib/d3_range5_20261219/ORDER.md)
persists at fixed couplings and the [interval entropy](contrib/d3_range5_20261219/LIMITS.md)
on $(n+7)\ell$ physical sites is $(n/6+o(1))\log\ell$
for $1\ll\ell\ll \min(J,\sqrt{g^3/x})$ in a moving window.
The hierarchy is severe and a fixed-coupling CFT is open.

With three-site interactions a [qutrit selector](contrib/d3_range3_20261219/ORDER.md)
has arbitrary fixed-coupling marker periods with polynomial control
scales and arbitrary bits in the leading packet. Its intercell
data dynamics remain open.

With **three consecutive sites** per interaction, a
[four-state construction](contrib/d4_range3_20261219/README.md)
gives leading free $c_L=c_R=n/2$ at every even $n$ after
unrestricted finite-ring selection. Its two additional letters
serve both as markers in runs and as carriers when isolated.
At small fixed couplings their joint occupation indicator has
a [physical Bragg peak](contrib/small_marker_order_20261219/README.md)
at the target period on compatible-ring ground-state limits.
[Positive symmetric-part certificates](contrib/d4_range3_20261219/certificates.txt)
reach $n=16$, with leading $c=8$. The [full thermal response](contrib/small_marker_order_20261219/THERMAL.md)
tracks the leading free modes in a moving temperature window for
both three-site models. Their [physical interval entropies](contrib/small_marker_order_20261219/ENTROPY.md)
have logarithmic coefficient $n/6$ with the length and coupling
scales taken together. Scaling dimensions and
stability at fixed microscopic coupling remain open.

A separate [five-state model on three consecutive sites](contrib/d5_range3_20261219/README.md)
achieves an unrestricted finite-ring selection and leading free
$c_L=c_R=n/2$ at every even $n$. At small fixed couplings the [exact wall mask](contrib/small_marker_order_20261219/README.md)
is periodic in every compatible ground sector. A tag next to the
wall records the two possible carrier emissions. At fixed small mixing the leading
data operator is a Majorana bilinear plus a scalar.
The price requires high precision and the crossings need no
separation in momentum. This uses longer range than the
nearest-neighbour models below.

At **d=6** a [recorded two-species chain](contrib/d6_recorded_20261219/BAND.md)
now selects any even $n$ and gives free $c_L=c_R=n/2$ at the first
data-dependent order for sufficiently small fixed readout. Its
asymmetric transfer has positive symmetric part. The proof allows
multiple crossings and takes the weak-coupling limit on finite rings
first. [At fixed small couplings](contrib/d6_recorded_20261219/ORDER.md)
the markers have a physical Bragg peak and low momentum copies
with exponentially small energy differences. The [matched bond](contrib/d6_recorded_20261219/HIERARCHY.md)
has spacing scale $t^2/4$ with 15 reversible transitions.

Also at **d=6** a [single-species trimer](contrib/d6_trimer_20261218/README.md)
has $2n$ simple leading Majorana crossings with no accidental integer
momentum relations for almost all controls in its open region. At
$n=12,16,20$ [rational centers](contrib/d6_trimer_20261218/FINITE.md)
give leading free $c=6,8,10$. The six levels include all data, carriers
and markers. Competing masks lose in the small-coupling limit on each
large compatible finite ring. The [low spectrum](contrib/d6_packet_20261218/README.md)
is controlled for $J^2t\to0$. The [physical entropy](contrib/d6_entropy_20261218/README.md)
has coefficient $n/6$ in translation-invariant ground states for
$\ell\to\infty$ with $\ell(\sqrt t+1/J)\to0$, also on infinite rings
understood as thermodynamic limits.
Taking the thermodynamic limit first, the [pressure bound](contrib/d6_pressure_20261218/README.md)
gives the thermal coefficient in the window $\sqrt t\ll T/\Delta\ll1$
for $\Delta=h^2t^{25}$ and local marker error density $O(t^6)$.
At sufficiently small fixed coupling a [Bragg peak and a positive
cost of incompatible lengths](contrib/marker_order_20261218/RINGS.md)
hold for the full physical chain. The ground space has
[exactly three material letters per period on average](contrib/marker_order_20261218/CHARGE.md),
with a uniform energy cost per added or removed letter. There
are $n+3$ distinct [periodic ground states](contrib/marker_order_20261218/MOMENTA.md)
in infinite volume and translated copies of low levels within
[$C\tau e^{-aL}$ on the ring](contrib/marker_exponential_20261219/SIX.md). Infrared matching remains open.

At **d=7**, a fixed-wall Majorana construction gives $2n$ simple
crossings for every even $n\ge2$. The positive momenta and $2\pi$ are
[rationally independent](contrib/d7_all_even_20261218/README.md) at almost
every control point in the region and at both rational centers.
The full physical ground space selects
the $n+3$ translated wall masks at sufficiently small fixed $t>0$ on
long compatible rings. The local expansion gives the band at $t^{10}$
with $O_n(t^{12})$ local error and the wall comparison extends to pressure.
Finite certificates give leading $c=7,8$ with a severe coefficient hierarchy.
[Growing-interval entropy and spectral comparison](contrib/d7_scaling_20261218/README.md)
give physical $S/\log\ell\to n/6$ when $\ell\to\infty$ and
$\ell/J+\ell t^2\to0$.
At fixed coupling an [exact torus reduction](contrib/d7_torus_20261219/README.md)
leaves a weak even fermion action with pairing. The remaining
[infrared question](contrib/d7_torus_20261219/INFRARED.md) includes
an odd-size shift determined by the endpoint Pfaffians.
[Physical bond](contrib/d7_majorana_20261218/README.md) ·
[Band proof](contrib/d7_majorana_20261218/BAND.md) ·
[Sector proof](contrib/d7_majorana_20261218/SELECTOR.md)

At **d=7** the original bond has certificates for eight simple Fermi
points at n=4 and n=5, and ten at n=6, 7 and 8, with all 55 unordered
pair sums distinct in the five-mode examples. Adding one diagonal
two-site projector gives ten crossings at n=5 and twelve at both n=6 and
n=7. These six-mode examples separate all 78 sums. Small slopes and
coefficient hierarchies remain important. In a simpler real five-mode
member a matched one-loop flow drives a pair transfer to strong coupling.
[Original bond at eight bits](contrib/d7_eight_bit_20261207/INTERFACE.md) ·
[Six-mode certificates](contrib/d7_readout_growth_20261207/README.md) ·
[One-loop stability test](contrib/d7_cooper_flow_20261207/README.md)

A separate
all-size proof gives two nonresonant leading modes for every n≥3.
The two swap magnitudes can approach equality and can be exactly equal
on n divisible by four. The proof also bounds the count in its specified
large-mass regime. At n=3 the six real weak coefficients can lie within a factor
of 1.65, and alternatives with fewer terms or tied swap phases are
available. The full microscopic coefficient hierarchy and interacting
infrared matching remain material. A nonzero-port comparison selects
the original cell pattern on compatible rings with K=0.
[Seven-bit retuning](contrib/d7_seven_bit_retuning_20261203/README.md) · [November 29 work and evidence](contrib/d7_campaign_20261129/README.md)

A different seven-state Hamiltonian sends two carriers out of a three-site
marker run and reads the same bit index on the two arms. The limiting
transfer is a positive definite Gram matrix. For every $n$ a physical
bond with finite carrier parameters gives exactly $n$ simple leading
Fermi pairs in its selected finite-ring limiting code. The construction
uses 15 reversible transition supports and large coefficient ratios.
One extra imaginary exchange splits all pair-sum resonances at every
$n$ on any fixed nonzero ratio, including equal magnitudes. For
almost every small field at suitable fixed hoppings there are
[no nonzero neutral resonances](contrib/d7_equal_trimer_20261219/README.md) at any order. A 32-bit member with equal
weak coefficients certifies 64 simple crossings and 2,080 distinct
sums. With strict scalar selection and sufficiently small fixed
coupling, the [mobile marker theorem](contrib/d7_trimer_order_20261219/ORDER.md)
gives a physical Bragg peak at $2\pi/(n+3)$, unrestricted material
filling exactly $3/(n+3)$ on long compatible rings and exponentially
close spectra in momenta separated by this wavevector. Which
interacting modes survive remains open. [Chiral proof](contrib/d7_fixed_coupling_20261207/CHIRAL.md) ·
[Finite bond](contrib/d7_trimer_translation_20261207/SIMPLE_BAND.md) ·
[Unrestricted ground-energy proof](contrib/d7_trimer_translation_20261207/FILLING.md)

Both carriers of the original bond start at the same junction. Its transfer is a reflected submatrix of a positive Gram matrix. The signed endpoint crossing count stays small at zero background. On both six-bit witnesses, keeping only the proposed dimer hoppings gives zero crossings. The full bond gives ten. A different rule that sends one carrier across its cell gives 2(n−1) crossings counted with multiplicity for suitable backgrounds if the walls stay inert. Simple roots and separated pair sums are certified for n=3 through 10. With walls built from the head letter, a competing internal hop survives at order 1/D_b² on the open two-cell segment at every fixed n≥2, where D_b is the wall penalty. This result allows unrestricted wall motion. [December 3 audit](contrib/d7_obstruction_audit_20261203/README.md) On the periodic head-wall chain the leading band still reaches the maximal 2(n−1) simple Fermi points at n=3 and 4 (certified; n=4 needs a field on R1), but every intercell hop passes through one junction, the transfer is nearly rank one, and the window of weak backgrounds that keeps all modes shrinks from about 1e-6 at n=3 to 1e-15–1e-12 at n=4. [Periodic head-wall chain](contrib/d7_periodic_wall_20261203/README.md)

At **d=8**, a two-state wall and six bulk states realize $F_n$ simple
leading Fermi pairs with $\liminf F_n/n\ge0.47807245\ldots$ and all
unordered momentum sums separated, using one exchange-to-field ratio
$\chi/u=\pi/3$ across the family. At fixed $n$ the microscopic couplings
can be chosen independently of ring length. On sufficiently long compatible
rings every ground state has the intended wall spacing, up to translation,
and a competing wall sector costs a positive size-independent energy.
A 32-bit member has exactly 15 leading modes. An equal-walk 40-bit
member has at least 16. The local Hamiltonian matches the band at
order $t^{12}$ with an $O_n(t^{14})$ interaction error per cell, uniformly
in ring length. A nonzero connected interaction is certified at that
order for two bits. The infrared central charge at fixed nonzero
couplings remains open. [Local matching](contrib/d8_microscopic_matching_20261207/NORMAL_FORM.md) ·
[All-size band theorem](contrib/d8_arbitrary_chirality_20261207/analytic.md) ·
[Ground-sector comparison](contrib/d8_uniform_walls_20261207/README.md) ·
[Explicit examples and matching](contrib/small_d_campaign_20261207/README.md)

The modified **d=9** family also has an all-size proof of
pair-sum nonresonance and ground-sector selection.
At each of the original frozen bond's seven published finite members,
the $n+1$ translated boundary patterns are selected at nonzero coupling
uniformly in compatible ring length. A mobile vacancy changes this
question because its hopping preserves order in the sequence of occupied
sites. [Original frozen selector](contrib/unbounded_c_translation_review_20261207/FROZEN_NINE.md) ·
[Physical translation across the families](contrib/unbounded_c_translation_review_20261207/README.md)
Local bounds and complete three-cell fourth-order matching strengthen its
finite-coupling evidence. The original d=10 response is checked through
N=14 (20,058,300 gap states), and a signed defect bound simplifies the
second-cumulant comparison. Uniform response and higher connected terms
remain open. [November 28 results](contrib/unbounded_c_campaign_20261128/FIRST_RESULTS.md)

For the 24-state lift, the [prescribed-array comparison](contrib/vacancy_seam_20261219/ARRAY.md)
costs $o(J)$ per translated contact at half filling, uniformly
in distance. The [resulting defect gap](contrib/vacancy_seam_20261219/DEFECT.md)
holds at fixed compatible particle count including nonzero ports.
This treats sector selection by comparing lattice energies directly.
The microscopic infrared identification remains open.

For one-vacancy lifts at half filling the [physical entropy](contrib/vacancy_seam_20261219/ENTROPY.md)
gains a $1/3$ log coefficient relative to the ordered material
marginal on intervals growing as a small power of $t/J$.
[Examples](contrib/vacancy_seam_20261219/LIFTS.md) include
a five-state lift with coefficient $7/3$. The [real-time estimate](contrib/vacancy_seam_20261219/DYNAMICS.md)
concerns slow material observables in a growing time window.

## d = 2: a candidate counterexample with c = 2

The chain is

H = Σ_j [ (X_j X_{j+1} − Y_j Y_{j+1})/2 + (X_j Y_{j+1} − Y_j X_{j+1})/160 + 10 Z_j Z_{j+1} ] + h_z Σ_j Z_j, with h_z = −19.976047,

together with a family of neighbours of it. One of them, proposed by Pace, adds a small XX + YY term (hopping phase 1.53). Off the symmetric line the quartet's momentum mismatch cuts off charge locking (open item 5), which makes the phase-1.53 bond the candidate for an infrared c = 2.

The strong ZZ term, with the field near its blockade value, leaves a dilute gas of blockaded particles. Their direct hop (the XY − YX term) is tuned down to the size of the next-nearest hop that the pairing term XX − YY generates at second order. The particles then move on a zigzag ladder whose band has two valleys, and the proposed infrared theory is a two-component Luttinger liquid with c = 2.

The spread of couplings is one small parameter ε = Δ/V (pair amplitude Δ = J_x − J_y, blockade energy V = 4J_z), not three tunings. The next-nearest hop exists only at second order, |t₂| = Δ²/2V, and the direct hop 2D is set equal to it (D = 1/160 above), giving the ladder εΔ : Δ : Δ/ε. The field sits at the blockade value plus a remainder of order t₂ that sets the density. As ε → 0 only the hopping phase, the pairing strength and the density matter, and the readings agree at V/Δ = 40 and 80.

The same family also contains a much simpler point at V/Δ = 4, on its tuning condition (REPORT §9.213). After a π/4 rotation it is the four-term chain

H(δ, h) = Σ_j [ ((1+δ)/2) X_j Y_{j+1} + ((1−δ)/2) Y_j X_{j+1} + Z_j Z_{j+1} ] − h Σ_j Z_j,

which reads c ≈ 2 in a narrow wedge below a staggered-chirality ordering line, with δ = 3/16, h = 1.783 the cleanest point. A c = 3/2 reading reported here on 2026-11-18 was withdrawn on 2026-11-19 (REPORT §9.209b).

Evidence, all numerical:

- The large-blockade bonds. Parity-resolved DMRG on open chains of L = 64, 128 and 256, with no projection, converged in bond dimension up to χ = 1024, reads c = 2.00 for the bond above and for the phase-1.53 bond from the entropy difference between L = 128 and 256, which passes the pre-registered test at both. From 256 to 512 at χ = 2048 they read 1.95 and 1.98, where an exact c = 2 control reads 1.95. Four further tuned bonds (two densities, V/Δ = 40 and 80) read 1.94 to 2.03 at χ = 768. Independent CPU and GPU codes agree (REPORT §9.178, §9.186, §9.192, §9.203).
- The four-term chain. At δ = 3/16, h = 1.783 the infinite chain reads 1.97 ± 0.01 and open chains from L = 96 to 384 read 1.96 ± 0.08. A nearby one-boson point reads 1.00 with the same estimator, and across the wedge c(h) reads 1.7 to 2.7 between L = 128 and 256. An independent DMRG code reproduces the open-chain states to L = 128 ([contrib](contrib/d2_xy_yx_chirality_imps_20261118/README.md), [review](contrib/qubit_c2_status_20261123/README.md), REPORT §9.212, §9.216).
- The effective model. The second-order model of the blockaded particles reads c = 1.99 to 2.00 on the infinite chain at three densities, out to correlation lengths of 500 to 600 sites. Its open chains read 1.82, 1.88 and 1.93 over the same three size doublings, approaching 2 from below while the qubit chain approaches from above (REPORT §9.163, §9.179, §9.205).
- The mechanism. One particle from each valley binds into a pair in the dilute limit, which alone would give a pair liquid with c = 1. At the candidate density the inter-valley backscattering responsible is irrelevant if the pseudospin Luttinger parameter K_s exceeds 1. K_s reads 1.2 to 1.5 in the effective model, 1.4 to 1.6 on the large-blockade chain at L = 256, and 1.8 to 2.0 on the four-term chain (REPORT §9.160, §9.161, §9.182, §9.214).

A separate [open-strip measurement](contrib/qubit_p153_vertex_20261219/FOUR.md) at the four-term point fits all three channels with ten parameters and speeds near .054 and .317 at 256 sites. At a 5% raw joint tolerance the [minimum reciprocal speed ratio](contrib/qubit_p153_vertex_20261219/SPREAD.md) is 4.34–4.36 even and 4.22–4.24 odd. With [unequal right and left speeds](contrib/qubit_p153_vertex_20261219/TILT.md) the ratio must still exceed three. This assumes independent Gaussian currents reflected within each pair, controlled smooth probes and the stated energy identification. The [flux prediction at phase 1.53](contrib/qubit_p153_vertex_20261219/PHASE128.md) fails on the 128-site state. Its [covariance and energy alone](contrib/qubit_p153_vertex_20261219/TWO128.md) favor unequal speeds within that model. Size dependence and operator matching remain unresolved.

Open, before this is called established:

1. Convergence at the largest sizes. The entropy at L = 512 still moves by 0.010 to 0.012 from χ = 1536 to 2048, just above the registered 0.01 (REPORT §9.199, §9.203). On the four-term chain the L = 512 entries fail the convergence filter, and dropping the smallest length moves the fits appreciably.
2. Entanglement scaling on the infinite large-blockade chain. Two attempts did not converge, because the finite-χ state breaks particle number (REPORT §9.183, §9.187).
3. The pseudospin gap. In the effective model the pair gap is seen directly at low density and closes near n ≈ 0.07, against the candidate's 0.19. The registered test puts the candidate on the gapless side in substance, and falls short of the letter only because no single density shows the gap above three errors on both chains at once (REPORT §9.188, §9.204).
4. The V/Δ = 8 reading. On the bond re-tuned to its tuning condition, the infinite chain still reads about 1.5 and open chains read 2.4 to 2.5 from L = 128 to 256. A charge-four correlator shows the pair phase locking there within about 100 sites, against an extrapolated 10⁴ at V/Δ = 40 (REPORT §9.223).
5. Charge locking. The chain conserves only parity, so particle number is emergent. A number-changing term O₄ (two inter-valley pairs, scaling dimension 2η_pair ≈ 1.25 to 1.29) is relevant, and on the symmetric line its momentum matches. A cosine of dimension x whose operator carries momentum q locks only if q < 2xM, with M its soliton mass, so at the phase-1.53 bond (q₄ ≥ 0.0104) locking needs a locking length below 273 sites. Two measurements on the qubit chain, each calibrated in an exact one-mode analogue (an XXZ chain plus a cos 2θ anisotropy with the same dimensions and free ends), exclude that. The anomalous pair correlator, first order in the quartet coupling, measures that coupling at each bond (L = 128, both sectors, data from the V/Δ = 8 rerun session). At the phase-1.53 bond it gives a zero-mismatch locking length of 6900 to 19600 sites, and on the symmetric line 6200 to 16000; the coupling at phase 1.53 is 5 to 15% below the symmetric-line one. The pair exponents, second order, give at least 1163 to 1922 sites if the coupling is the same at the two bonds, and exclude locking at phase 1.53 for any coupling ratio at the measured errors. The valley exchange maps φ to π − φ exactly, so the coupling's magnitude is even in φ − π/2. Entanglement cannot decide this, because a phase locked with free ends raises c_two. This assumes the two-boson identification, and that the analogue fixes the correlator's first-order amplitude to within the factor 10 margin in coupling (REPORT §9.224). On the symmetric line the same correlator says the quartet probably locks beyond about 10⁴ sites, so c ≈ 2 there would be a long crossover (REPORT §9.161, §9.162, §9.224; [collaborator note](contrib/collaborator_notes/qubit_c2/notes_qubit_c2.pdf), Sec. 6). The earlier finite-ring quartet response and mismatch are in [quartet](contrib/qubit_detuned_quartet_20261118/README.md) and [dressed modes](contrib/qubit_finite_density_modes_20261118/README.md).
6. Operator identification. On the four-term chain the measured exponents fix the locking question only once one knows which operators carry them. Under one natural two-boson dictionary the quartet is the only relevant generic locking harmonic, while a different assignment reproduces the same exponents with no relevant locking. The pair momentum is now measured to be π, so the quartet sits at momentum zero. If the pair is a vertex operator, the quartet's dimension follows from the pair exponent and is 1.7 to 1.84 depending on the estimator, weakly relevant. The direct measurement of the quartet, first quoted as x4 ≈ 2.05 ± 0.2, is biased high by its filter (REPORT §9.219). Corrected for that bias it reads x4 ≈ 1.5 to 1.7 at L = 384, and 1.4 to 1.8 over sizes, bond dimensions and filter widths, so the direct and inferred values now agree and lean toward a relevant quartet, in which case c ≈ 2 would be a long crossover to c = 1. This is a corrected reading and not a calibrated dimension. A richer fit moves one of the two operators to about 2.0, and neither the charge of the operator nor its coupling is established (REPORT §9.217, correction). Koo–Saleur on rings does not resolve the chain at reachable bond dimension. The bulk velocities and the compactification are the missing measurements ([audit](contrib/qubit_ir_cft_team_20261123/README.md), [list](contrib/qubit_ir_cft_team_20261123/TODO.md), REPORT §9.215, §9.216, §9.217, §9.219).

Pace's earlier runs of the phase-1.53 bond read a downturn from L = 64 to 128 on states that were not fully optimized ([record](contrib/d2_tenpy_20261109/RESULT.md), [rational bond](contrib/d2_dmrg_priority_20261109/SIMPLE_PARITY_CANDIDATE.md)). The converged rerun lies lower in energy and reads 2.2, so the downturn does not reproduce (REPORT §9.167). Their [transverse-DM deformation](contrib/counterexample_push_20261109/FACILITATED_ROUTE.md) reads c ≈ 1, and their [symmetry audit](contrib/d2_priority_audit_20261109/UNIFORM_Y_SOURCE.md) allows a small uniform Y source.

## Elsewhere at d = 2

For the rank-one parents with diagonalizable equal-modulus transfer,
[the gap](contrib/qubit_elliptic_20261219/LOCAL.md) on nonclosing
rings has the extra factor $|1-u^L|^2$ relative to $L^{-2}$,
including at irrational phase $u$. Their [bulk thermal entropy](contrib/qubit_elliptic_20261219/THERMO.md)
still has square-root order. At primitive resonances the
[joint weak-coupling bounds](contrib/qubit_uniform_gap_20261219/README.md)
also resolve the extra low levels on partly compatible rings.
The [Jordan case](contrib/qubit_jordan_thermo_20261218/README.md)
has slower entropy decay. These are nonconformal mechanisms.

Away from this family no chain with c > 1 was found in about 103,000 sampled chains, targeted searches, or the literature (REPORT §9.110 to §9.150, refereed only where noted). A recalibrated screen of the uniform sample bounds any open c > 1 region at about 0.1 percent of bond space.

- c ≤ 1 is derived at the physics standard at generic points of every symmetric class: U(1), free fermion, XYZ, cyclic, parity (outside the corner above), staggered charge, and the singular strata. On the time-reversal strata T and K_I it holds given a one-species assumption, and the sheet K_II is open. Isolated multicritical points on the strata have not been inventoried.
- The XZ point, the only bond with a second decoupled gapless species, gives no c > 1. Its neighbourhood, which reads c ≈ 1.3 on open chains to L = 256, is a gapped Néel bulk seen through a slowly relaxing cat, confirmed at L = 512.
- Close to the ferromagnetic Heisenberg point every conformal bond has c ≤ 1, given standard semiclassics (refereed, and checked on 48 lattice bonds).
- Where a symmetry makes two soliton valleys degenerate, the two-valley gas does not mix, so c = 1.

Open here: generic bonds with no symmetry, and attractive liquids whose U(1)-breaking is as large as the exchange (REPORT §9.127). This region includes single-species c > 1 theories such as Z₅ parafermions and three-state Potts order next to a floating liquid (c = 9/5). A structured search for exact maps into the nearest-neighbour class found no c > 1 model (REPORT §9.134). Searches for a second gapless sector at strong U(1)-breaking, through a staggered Ising transition inside an incommensurate liquid or accidental two-valley soliton onsets, found neither. The c ≈ 2 wedge they turned up instead belongs to the candidate family above.

## Conditional constructions with c > d − 1

These chains use gapped auxiliary states to produce logical bands with many Fermi points. The number established at each cell size and the infrared assumptions depend on the construction. At d = 7 and 8, the leading count grows at least linearly along a sequence and the exact wall-position comparison holds at fixed couplings. For the eight-state terminated selectors the exact fixed-coupling wall comparison extends to [low-temperature pressure and finite-aspect-ratio traces](contrib/d8_gibbs_walls_20261218/README.md). [Growing-interval entropy, low spectra and a two-sided thermal window](contrib/d8_scaling_20261218/README.md) are proved as the coupling tends to zero. A fixed-coupling lattice-to-CFT theorem remains open. [Eight-state results](contrib/small_d_campaign_20261207/README.md)

1. d = 9 and 10, the [markerless chains](contrib/markerless_d9_d10/README.md). Nine material states with frozen cells give predicted c = n, and one uncoloured vacancy gives c = n + 1 at d = 10. Every head moves by one rule, so the legal sector and the cell pattern are exact invariants, which removes finite-K leakage. The band data are certified with C84's pipeline at n = 9, 10, 11, 12, 14, 16 and 20 (predicted c up to 21 at d = 10), not for all n. An AI referee confirmed the frozen chain and re-checked the corrected mobile bond.
   - A modified d = 9 bond, with a biased clock and an L1 readout, has [2n simple, pair-sum-separated roots for every n](contrib/markerless_all_n_20261118/README.md), plus [local interaction bounds independent of volume and exact ground-sector selection](contrib/markerless_uniform_matching_20261118/README.md) on compatible rings at nonzero port coupling.
   - For that modified d = 9 bond the lattice-to-CFT step is now [reduced to one proposition](codex/work_Cd63d/README.md) about weakly interacting lattice fermions on a torus. The gapped clocks and charged heads are summed out exactly to all orders, and given the proposition the low spectrum on L = (n + 1)M has c_L = c_R = n for every n (REPORT §9.249, refereed). Its multichannel infrared part is close to Mastropietro and Porta (arXiv:2108.13708), and its finite-size part is open even for one channel.
   - For the d = 10 mobile chain, [finite certificates](contrib/markerless_mobile_control_20261118/README.md) compare the intended sector with competitors at N = 20, V = 2, J/t = 1/25, and one uniform susceptibility channel at half occupancy is [proved](contrib/markerless_thermodynamic_selector_20261118/README.md). The [microscopic sector gap](contrib/vacancy_seam_20261219/TEN.md) now holds at half filling and compatible count for sufficiently small fixed $J/t$, both for the original certified members and separately for the modified lift at each $n$. An explicit dressed-band budget and the severe coefficient hierarchy remain open.
2. d = 11 (frozen, c = 11) and d = 13 (mobile, c = 14), in [contrib/small_d_note/](contrib/small_d_note/note.pdf). Certified finite members with AI referee checks, and a red-team review of d = 13. The [independent audit](contrib/counterexample_push_20261109/README.md) leaves the d = 13 model-specific hypotheses open. A [d = 12 mobile proposal](contrib/mobile_below_13/README.md) has additional heuristic dynamical steps.
3. d₀ = 4464, with predicted c = n + 1 for every n (C39, C42, C44, C45). The finite inputs are proved and refereed. The conclusion is conditional on the stated Wilsonian input.
4. Growing d with c/d → ∞. A sparse species-graph family has predicted c = (p+1)(p²+p+1) + 1 at d = O(p² log p) ([argument](contrib/research_continuation/PROPOSED_COUNTEREXAMPLE.md), [infrared audit](contrib/research_continuation/IR_AUDIT.md)).
5. Numerics agree. The logical vacancy model gives c = 2.0, 2.9 ± 0.1 and 3.98 ± 0.05 at n = 1, 2, 3, and the projected d₀ = 4464 chain gives c = 3.00 ± 0.02 at n = 2.

## A replacement bound

The proposed replacement is A = Σ_a c_a v_a ≤ π M log₂ d, with M the gauge-optimized bond half-spread. It is proved for quasi-free chains (A ≤ 2M, sharp), for free-fermion and classical chains, and for WZW sectors coupled to on-site symmetries. Every solvable family satisfies it, and an adversarial search found no violation. The general case reduces to C(d) = sup_L L(E_{2L} − 2E_L)/M < ∞.

- d = 2, U(1) class (XXZ plus DM along z plus field). C(2) is finite on every bond, every row proved and refereed by AI agents (REPORT §9.94 to §9.109, §9.207). The ferromagnetic strip is closed by a uniform counting bound on the Bethe roots, and the easy-axis side has C = 10781. On −1 < J_z/J ≤ −1/√2 the constant is explicit, L(E_{2L} − 2E_L)/M ≤ 2π sin η + π²/4 ≤ 6.91 with J_z/J = −cos η (REPORT §9.210, checked by the coordinator, not yet refereed), and on −1/√2 ≤ J_z/J ≤ 0 it is 2√2π + 4(√2 − 1) ≈ 10.5, against about 10²⁰ before (REPORT §9.249, refereed). The true supremum there appears to be about 2.3.
- d = 2, zero-field XYZ, the first class without U(1). L(E_{2L} − 2E_L)₊ ≤ 550πM for every coupling triple and L, through the eight-vertex TQ relation and an ordered counting equation, odd rings included (REPORT §9.249, refereed after minor repairs). The constant is loose by a factor of about 400. The unrestricted bond with axial DM and field, which contains the c ≈ 2 candidate, is open.
- General d, three theorems (REPORT §9.207). For every chain, (L e₀ − E_L)/M → 0 uniformly in the bond at fixed d, a qualitative result with no content at reachable sizes that does not bound A. Two-species exchange chains with any internal register obey A ≤ 2M at zero interaction. Critical ferromagnetic Potts chains at Q = 3, 4 obey a crossover-free bound inherited from XXZ, which covers the neutral c = 4/5 sector.
- Cell constructions. For gapped cells coupled at second order through one bond per interface, with quadratic effective dynamics, the sum of Fermi speeds is at most C d⁴ times the largest bond norm, uniformly in the cell length and the number of modes. The budget extends to all orders for g/Δ ≤ 1/(1728√10 d) as long as the effective dynamics stays quadratic. With interactions the sum of renormalized velocities is not controlled (REPORT §9.210, §9.211, not yet refereed). The Fermi velocities of the d = 9 chain lie within a factor 76 of each other at n = 9, not on the 10^−2.74 ladder quoted earlier (REPORT §9.211).

A general finite C(d) is still open. A second attempt sharpened the qualitative theorem and showed that the existing exact-marginal joins cannot reach O(1/L) on explicit d = 1536 bonds (REPORT §9.249). Free rings at fixed couplings carry an oscillating 1/L zero-mode term, so L(E_{2L} − 2E_L) need not converge and can be negative, while its limsup is still the Casimir value (π/4)Σ c_a v_a.

## Small d other than 2

At d = 3 to 7, nothing above d − 1 in symmetric families. A Casimir-type bound Σ c v ≤ 2π‖h‖ is false (SU(N) chains with rank-2 symmetric representations, from N = 7).

## Where help is most useful

1. An independent reproduction of the d = 2 candidate. Either Hamiltonian above, any DMRG code, L = 128 and 256 at bond dimension 768 or more.
2. The missing qubit measurements in the [prioritized list](contrib/qubit_ir_cft_team_20261123/TODO.md), above all the two bulk velocities, the compactification, and the quartet's charge and locking amplitude. The pair momentum is now measured (REPORT §9.216).
3. Lower the fixed-wall construction below seven states, reduce its coefficient hierarchy and control the interacting modes. Compare the physical coefficient spreads, perturbation windows and finite-conversion spectra for competing schedules.
4. Constructive RG and microscopic matching for the cell constructions: resolve the modified d=9 sixth-order correction, and control the original d=10 local susceptibility and higher connected remainder. The [campaign overview](contrib/unbounded_c_campaign_20261128/README.md) and [audited results](contrib/unbounded_c_campaign_20261128/FIRST_RESULTS.md) distinguish the hypotheses and remaining numerical tasks.
5. A general proof of the replacement bound (a finite C(d) at any d ≥ 2 beyond the classes above), or the qubit bonds beyond the U(1) and XYZ classes.
6. A finite-size (cylinder or torus) theorem for weakly interacting multichannel lattice fermions. With REPORT §9.249 it would make c → ∞ at d = 9 rigorous.

All of this was produced with AI assistance (Claude Opus 5.5 and Claude Fable 5 coordinating, with gpt-6-astra, gpt-6.2-astra and gpt-6.3-astra runs).
