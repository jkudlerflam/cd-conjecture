# Dated updates

Announcements of each research round, newest first. They were moved here from the README and STATUS.md on 2026-11-24 without changes. Several are superseded by later entries, so read the summary in the README's "Where things stand" first. The older material at the bottom is not in date order.

## 2026-12-20 — A fixed-ratio entropy law for physical qubits

[Doubling the interval](contrib/qubit_cluster_20261219/FLUCT_INCREMENT.md) adds
$\log(2)/3$ to the actual entropy in strict occupation, including
the untilted ground state, in ordered limits. The limiting entropy
function has a convergent constant after subtracting its leading log.
There is also a one-site increment law.

## 2026-12-20 — Uniform defect estimates for five-site alignment

[Two local rotations](contrib/qubit_five_20261220/UNIFORM.md) give size-independent bounds on the physical defect densities of the four-state code. On compatible rings wrong joins have density $O(1/T)$ and bad five-bit windows $O(1/T^2)$.

## 2026-12-20 — Four-state word alignment with five consecutive qubits

[Three reversible moves](contrib/qubit_five_20261220/README.md) suffice to charge all six spurious joins of the four-state code using five-site qubit terms. This resolves alignment at the shorter support. Parent dynamics are still needed.

## 2026-12-20 — Fixed-coupling order of the six-qubit family

[Full-period order](contrib/qubit_six_20261220/ORDER.md) persists at sufficiently separated finite couplings, with a five-qubit observable and exponentially accurate momentum copies. The estimates include small six-qubit perturbations.

## 2026-12-20 — Rational six-qubit matrices with certified precision

The [coefficient generator](contrib/qubit_six_20261220/COMPILER.md) supplies the full Hermitian six-qubit matrix for rational inputs near the alternating parent penalty. A direct reconstruction checks a dense complex example to 100 digits.

## 2026-12-20 — Unbounded interval logarithms on six consecutive qubits

The [six-qubit family](contrib/qubit_six_20261220/MATCHING.md) has physical entropy $(n/6+o(1))\log\ell$ on $5(n+6)\ell$ consecutive sites for every even $n$ in a moving window. The comparison includes the temperature coefficient, centred trace and low levels.

## 2026-12-20 — Uniform low levels and pressure for the six-qubit simulation

The [six-site qubit comparison](contrib/qubit_six_20261220/LOCAL.md) bounds the error per site by $O(R^{-2})$ in parent units, taking $T\ge R^4$. A count of virtual markers eliminates all three-alignment returns on clean regions.

## 2026-12-20 — Unbounded leading free charge on six consecutive qubits

**[Proved, computer-assisted.]** A [six-site qubit interaction](contrib/qubit_six_20261220/README.md) reaches $c_L=c_R=n/2$ for every even $n$ in ordered limits on unrestricted compatible rings. The key is an exact neighbourhood of the leading alternating five-state penalty. This shortens the support by one qubit. The hierarchy is severe and the fixed-coupling CFT remains open.

## 2026-12-20 — A single high cost for the six-qubit alignment

[Changing the last datum](contrib/qubit_seven_20261219/SHARED.md) removes a divergent diagonal scale. The two six-qubit moves now have the same seven-unit virtual energy in all 37 allowed surroundings.

## 2026-12-20 — Five-state word alignment on six consecutive qubits

[Two reversible moves](contrib/qubit_seven_20261219/LOCK.md) charge both possible phase switches in the five-state qubit encoding. The resulting six-site interaction has a uniform energy comparison. Simulating an arbitrary five-state bond at this support is a separate problem.

## 2026-12-20 — Charge thirteen on six consecutive qubits

A [six-site qubit interaction](contrib/qubit_seven_20261219/THIRTEEN.md) has physical entropy coefficient $13/3$ on growing intervals. It uses the two certified four-state inputs, an additional penalty scale and 150 qubits per selected cell. This leaves the nearest-neighbour question open.

## 2026-12-19 — A fixed nonzero scaled tilt dephases the full qubit interval

**[Proved in trace norm.]** For $K=|k|Z^{3/2}/\lambda$ the [full number-diagonal interval state](contrib/qubit_cluster_20261219/FLUCT_THRESHOLD.md) now holds at $\liminf K>0$, including ground states. A local angular velocity has vanishing conditional bias by remote independence. Absolute entropy needs a separate tail estimate.

## 2026-12-19 — Reconstructing every qubit count coherence from one phase law

**[Proved in trace norm.]** On occupied fluctuation intervals at $t\to0$, [one measured angle law](contrib/qubit_cluster_20261219/FLUCT_RECONSTRUCT.md) recovers the whole unaveraged state using Gaussian square roots and Fourier coefficients. This includes zero tilt and the vacuum mixture at attractive coexistence. The absolute law at zero tilt remains to be determined from the couplings.

## 2026-12-19 — An actual qubit ground-state entropy logarithm even at zero tilt

**[Proved in ordered limits.]** The [entropy difference](contrib/qubit_cluster_20261219/FLUCT_DIFFERENCE.md) between $lZ/\lambda$ and $Z/\lambda$ sites in the same occupied physical ground state has coefficient $1/3$ in $\log l$, with $\lambda\to0$ first. This holds even at zero tilt without number averaging. The absolute phase law cancels.

## 2026-12-19 — Measuring the entire qubit number-averaging cost with one mode

**[Proved.]** At zero limiting scaled temperature, [one local coherent phase measurement](contrib/qubit_cluster_20261219/FLUCT_PHASE_COST.md) recovers the full entropy gain of number averaging up to $o(1)$. The same measurement works in every larger fixed scaled interval, including in untilted ground states. The result determines the correction from the measured law, which may itself vary.

## 2026-12-19 — Small qubit rotations at zero tilt and zero temperature

**[Proved.]** On occupied fluctuation intervals, [all rotations by bounded multiples of $1/\sqrt Z$](contrib/qubit_cluster_20261219/FLUCT_SMALL_ROTATIONS.md) cost vanishing trace distance even at zero tilt as $t\to0$. One can pinch counts into boxes slightly narrower than $\sqrt Z$ at vanishing entropy cost.

## 2026-12-19 — Rényi entropies and the largest eigenvalue on physical qubits

**[Proved in ordered limits.]** In strict occupation the [long-interval qubit Rényi coefficient](contrib/qubit_cluster_20261219/FLUCT_RENYI.md) is $(1+1/r)/6$ for $1\le r\le\infty$ after the common count subtraction at zero limiting scaled temperature. This holds after number averaging and for actual qubits under the stated temperature or tilt conditions. A cyclic translation controls the full ordered interval and its top eigenvalue.

## 2026-12-19 — Entanglement mode density and all conditional Rényi orders

**[Proved for the occupied fluctuation state.]** The [entanglement oscillator count](contrib/qubit_cluster_20261219/FLUCT_SPECTRUM.md) per unit energy and unit $\log l$ tends to $1/\pi^2$. Every fixed positive Rényi order $r$ has conditional logarithmic coefficient $(1+1/r)/6$. At order two, a negative half log-log term cancels the count contribution.

## 2026-12-19 — One third of the long-interval logarithm in the occupied qubit gas

**[Proved in ordered limits.]** On the occupied branch at zero limiting scaled temperature, [interval entropy](contrib/qubit_cluster_20261219/FLUCT_LONG.md) on $lZ/\lambda$ physical qubits after subtracting $\tfrac12\log Z$ has coefficient $1/3$ in $\log l$. Send $\lambda\to0$ first and then $l\to\infty$. This holds after number averaging and for the actual state under the tilt or temperature conditions. The count alone contributes only $\tfrac12\log\log l+O(1)$ after subtraction.

## 2026-12-19 — An entropy determinant with a linear zero and a matrix jump

**[Proved.]** For fixed $0\le u<1$ the [occupied interval determinant](contrib/qubit_cluster_20261219/FLUCT_FISHER.md) has log coefficient $1/2+2(\operatorname{arctanh}(u)/\pi)^2$ with bounded remainder. Grouping the continuum into full cell spaces reduces the singular contribution to two explicit scalar determinants.

## 2026-12-19 — Combining the qubit count and conditional entropy determinants

**[Proved.]** At zero scaled temperature a [two by two interval determinant](contrib/qubit_cluster_20261219/FLUCT_DET.md) recovers the count variance and the full conditional entropy integrand to bounded log error at each fixed $u<1$. A first-order change of variables removes the singular mean constraint.

## 2026-12-19 — Controlling the small eigenvalues in long qubit intervals

**[Proved.]** For the zero-temperature occupied [conditional fluctuation state](contrib/qubit_cluster_20261219/FLUCT_BOUNDARY.md), the sum of $\sqrt{1-\nu_j^{-2}}$ over symplectic modes is $O(\log l)$. Exactly one unit singular value drops out under number conditioning. This controls the integral endpoint in the entropy formula after the qubit fluctuation limit.

## 2026-12-19 — Full Clifford transfer can still miss all crossings

**[Proved.]** At every length the [gate-chain coupling](contrib/d4_split_prices_20261219/CROSS.md) has rank $n$ at generic carrier price and weak read. At large price, even if one cancels both fields, its active quadratic pencil has no crossings for even $n$ and only the two forced zeros for odd $n$.

## 2026-12-19 — A four-state quadratic coupling with explicit one-cell fields

**[Proved at fourth order.]** The [18-pair gate model](contrib/d4_split_prices_20261219/CLIFFORD.md) gives a quadratic interaction between two compatible Clifford families across each marker. One-cell fields start one order earlier in the read strength. Exact gate and return checks cover every bit word through length eight.

## 2026-12-19 — A two-spin gate at every hop on four states

**[Proved in successive fixed-ring limits.]** A [modified four-state bond](contrib/d4_split_prices_20261219/GATE.md) uses the expensive A singleton to generate a two-spin gate on each B hop. It retains simultaneous emission, a fixed trimer and unrestricted length selection with a right endpoint price. A comparison by vector norms handles two heads on a single tape.

## 2026-12-19 — Exponential interaction rank with fifteen four-state exchanges

**[Proved at fourth order.]** A [four-state nearest-neighbour model](contrib/d4_split_prices_20261219/READ.md) selects every requested positive tape length $n$. For generic angles two neighbouring junctions do not commute, and each has [operator Schmidt rank $2^n-1$](contrib/d4_split_prices_20261219/RANK.md) after removal of one-tape fields. The permitted read strength shrinks with length. Rank alone gives no central charge.

## 2026-12-19 — Leading charge thirteen on four states

**[Proved with computer assistance.]** [Two nearest-neighbour points](contrib/d4_bidirectional_20261219/THIRTEEN.md) have 26 bits per period 30 and leading free $c_L=c_R=13$. One has seven speeds within 0.12 percent at scale $10^{-237}$. The physical interval entropy coefficient is $13/3$ in a moving window. This is a finely tuned finite member.

## 2026-12-19 — All tape lengths from the split-price pair

The [13-pair chain](contrib/d4_split_prices_20261219/SPACING.md)
selects any positive tape length on $J\ge2$ compatible cells
in its successive limits. A lone marker gives a triangular
restriction of the two free walks.

## 2026-12-19 — A simultaneous two-sided release on four states

A [new four-state bond](contrib/d4_split_prices_20261219/SPLIT.md)
releases a walker on each side of a five-run, retaining a
central trimer. The two emissions onto one side are blocked.
Unequal carrier prices evade a [common-price bound](contrib/d4_split_prices_20261219/README.md).

## 2026-12-19 — Unaveraged qubit states through the fluctuation scale

The [phase removal theorem](contrib/qubit_cluster_20261219/FLUCT_DEPHASE.md)
gives the actual qubit interval state at $lZ/\lambda$ sites
when $|k|Z^{3/2}/\lambda$ diverges, including ground states.
A further $\sqrt{\log Z}$ margin gives the order-one terms
of its entropy.

## 2026-12-19 — A distant reference for the qubit number phase

At vanishing scaled temperature [a remote phase measurement](contrib/qubit_cluster_20261219/FLUCT_REGISTER.md)
makes the occupied amplitudes smooth in count after removal
of a linear phase. The count and measured angle have vanishing
mutual information.

## 2026-12-19 — The collective phase at vanishing qubit tilt

A [smooth-mode measurement](contrib/qubit_cluster_20261219/FLUCT_ANGLE.md)
has an asymptotically uniform occupied phase in total variation
when $|k| Z^{3/2}/\lambda$ diverges. A logarithmic margin gives
entropy convergence for this angle.

## 2026-12-19 — Remote measurements and the pure occupied qubit field

At vanishing scaled temperature the [limiting occupied field](contrib/qubit_cluster_20261219/FLUCT_PURITY.md)
is pure on the full line. Even a distant measurement sensitive
to phase leaves the local occupied number-diagonal state unchanged
to vanishing weighted trace error.

## 2026-12-19 — Entropy at the physical qubit fluctuation length

The [interval entropy formula](contrib/qubit_cluster_20261219/FLUCT_ENTROPY.md)
includes a conditional Gaussian entropy on the occupied branch
and a full thermal Bose entropy in vacuum. It applies without
number averaging above a power temperature threshold or in
strict vacuum.

## 2026-12-19 — Resolving the number-averaged qubit interval state

The [operator local limit](contrib/qubit_cluster_20261219/FLUCT_STATE.md)
gives the full state after number averaging on an interval of
length $lZ/\lambda$. Occupied counts displace a common Gaussian
excitation state. The massive vacuum component is a thermal
coherent-state mixture.

## 2026-12-19 — Two quantum quadratures and the qubit interval count

A [joint characteristic function](contrib/qubit_cluster_20261219/FLUCT_WEYL.md)
now resolves both orthogonal quadratures together with count on
the occupied interval at length $l Z/\lambda$. The phase quadrature
requires a mean-zero test.

## 2026-12-19 — Integer count laws through qubit coexistence

The [local limit and entropy formula](contrib/qubit_cluster_20261219/FLUCT_LATTICE.md)
give individual occupied probabilities and the joint count entropy
on any fixed collection of disjoint fluctuation-scale intervals.
The vacuum part retains its thermal process.

## 2026-12-19 — Residual thermal counts on the massive qubit vacuum branch

[The physical low-density component](contrib/qubit_cluster_20261219/FLUCT_VAC.md)
has a nontrivial unscaled count law on $Z/\lambda$ sites
at positive scaled temperature. It is a Poisson process
conditioned on the intensity of a Gaussian field.

## 2026-12-19 — Gaussian count law at the qubit fluctuation length

For the [nearest-neighbour physical qubit](contrib/qubit_cluster_20261219/FLUCT_FIELD.md)
the joint law of counts on intervals of order $Z/\lambda$
has a Gaussian occupied component at scale $\sqrt Z$,
where $Z=\sqrt{\log(1/\lambda)}$. The zero-temperature
law rules out extending the shorter Poisson approximation
to this scale.

## 2026-12-19 — Qubit pressure saturation controls the fluctuation state

[Retaining the total count square](contrib/qubit_cluster_20261219/FLUCT_GAP.md)
bounds the relative entropy of the occupied fluctuation
modes against an oscillator Gibbs state by $o(R)$ on
a long block of scaled length $R$, including a cold
comparison for ground states.

## 2026-12-19 — Physical qutrit entropy with an unbounded logarithmic coefficient

[On five-site qutrit interactions](contrib/d3_range5_20261219/LIMITS.md)
the physical entropy on $(n+7)\ell$ sites is
$(n/6+o(1))\log\ell$ for $1\ll\ell\ll\min(J,\sqrt{g^3/x})$.
The free energy and finite-size levels also match in their
moving windows.

## 2026-12-19 — Keeping the qutrit spin chain at arbitrary small mixing

[The physical five-site interaction](contrib/d3_range5_20261219/COMPARISON.md)
keeps the full spin reference throughout $x\le g\le g_0$.
The residual energy per site is $O(x^9 g)$ at bounded
rotation radius.

## 2026-12-19 — Fixed-coupling marker order for the five-site qutrit family

[The period $n+7$ selected on five-site qutrits](contrib/d3_range5_20261219/ORDER.md)
persists in physical ground-state correlations with all
couplings fixed. The argument allows marker fluctuations.

## 2026-12-19 — Local control of the three qutrit penalties

The [five-site qutrit comparison](contrib/d3_range5_20261219/HIGH.md)
now places the high reductions on one schedule independent of
ring length. It retains the launch, both turns and local
costs for every guard failure.

## 2026-12-19 — Unbounded leading free charge on five consecutive qutrits

The [three-state pair source](contrib/d3_range5_20261219/BAND.md)
gives leading free $c_L=c_R=n/2$ for every even $n\ge2$.
The spacing proof compares all physical sectors in ordered
limits. This is a five-site interaction.

## 2026-12-19 — Recorded pair launch on five consecutive qutrits

A [three-state physical interaction](contrib/d3_range5_20261219/README.md)
on five consecutive sites produces two independently propagating
heads with a record of their shared initial bit. A virtual
return forbids guard entry without a physical six-site term.

## 2026-12-19 — Leading charge twelve at four states

[Two four-state nearest-neighbour examples](contrib/d4_bidirectional_20261219/TWELVE.md)
select 24 bits per 28 sites with leading $c_L=c_R=12$.
They have period 28 order at sufficiently separated fixed couplings
and physical entropy $(4+o(1))\log\ell$ on $28\ell$ sites in
a moving window. The speeds are of order $10^{-246}$.

## 2026-12-19 — Exact support minimum for the two-control wall maps

[An exhaustive rank test](contrib/d4_bidirectional_20261219/SUPPORT.md) rules out any seven ordinary matrix-unit pairs for the prescribed wall contractions at every nonzero real parameter choice. The minimum concerns this basis and these maps.

## 2026-12-19 — Nineteen reversible pairs at leading free charge nine

[Growing one pin](contrib/d4_bidirectional_20261219/NINETEEN.md) permits the original six swaps and the earlier one-sided spectator on the four-state charge-nine bond. The physical entropy window is unchanged. The constant-pin version uses 21 pairs.

## 2026-12-19 — Three fewer transitions in the fixed-pin four-state bond

[A one-sided spectator and one pin flip](contrib/d4_bidirectional_20261219/SHORTER.md) give 21 reversible pairs at leading free charge nine and 29 at ten and eleven. This preserves the velocities, selection, and entropy window. The number of controls and high exchange hierarchy persist.

## 2026-12-19 — The qubit droplet binding curve at every particle count

[The uniform binding theorem](contrib/qubit_cluster_20261219/PARTICLE_CURVE.md) matches the particle-rank bound with a smooth droplet. As the symmetric effective gas unbinds, a cluster of size $a\sqrt{\log(1/\delta)}$ captures a fraction $1-\tanh(\kappa a)/(\kappa a)$ of the best energy gain per particle, with $\kappa=\sqrt{\pi/\sqrt3}$.

## 2026-12-19 — A rank-dependent kinetic lower bound for qubit packets

[Testing by the ordered labels](contrib/qubit_cluster_20261219/PARTICLE_RANK.md) retains the gradient energy of a finite droplet when its particle count is comparable to $\sqrt{\log(1/\lambda)}$. The resulting lower bound is a one-variable variational problem.

## 2026-12-19 — Next term of the qubit vacuum threshold over all particle counts

[The all-count theorem](contrib/qubit_cluster_20261219/PARTICLE_EDGE.md) gives the exact order $\delta^2\sqrt{\log(1/\delta)}$ term in the binding gain as $\delta=u_c-u$ tends to zero. A per-particle bound excludes more favourable packets of arbitrarily low mean density.

## 2026-12-19 — Almost all particles of a near-optimal qubit packet see the occupied density

[The weighted split estimate](contrib/qubit_cluster_20261219/PARTICLE_SPLIT.md) bounds the fraction of particles in atypical boxes by $O(1/\sqrt B)$ at any fixed density tolerance, even for packets repeated at arbitrarily small mean filling.

## 2026-12-19 — Per-particle precision in the qubit energy separation

[The density-weighted bound](contrib/qubit_cluster_20261219/PARTICLE_UNIT.md) retains the kinetic and factorial costs even on arbitrarily sparse packet repetitions. It needs a bounded energy per particle in scaled units and no lower bound on the density.

## 2026-12-19 — Physical qubit entropy coefficient and first shift of attractive coexistence

[The first pressure correction and bulk entropy](contrib/qubit_cluster_20261219/FLUCT_SPIN.md) hold for physical qubits at $|k|=O(\lambda)$ through the quartet scale. The leading attractive coexistence line selects the occupied phase, with the crossover shifted toward smaller $w$ by an explicit positive multiple of $1/\sqrt B$ even at zero temperature.

## 2026-12-19 — Exact first correction to the resonant qubit gas pressure

[The matching pressure formula](contrib/qubit_cluster_20261219/FLUCT_PRESSURE.md) gives the complete order $1/\sqrt B$ term at zero and positive scaled temperature in the four detuned regimes. The branch weights are supported on the maximizers after including the oscillator pressure.

## 2026-12-19 — Coexisting branches in the qubit fluctuation energy

[The cell variance bound](contrib/qubit_cluster_20261219/FLUCT_CELLS.md) derives the quadratic interaction separately for occupied and vacuum components. It handles an offset of order $1/\sqrt B$ between the two pressure values without presupposing their weights.

## 2026-12-19 — Thermal-scale qubit excitation modes

[Removing the constant mode](contrib/qubit_cluster_20261219/FLUCT_MODES.md) gives trace compactness of excitations at scaled lengths of order $\sqrt B$. The limiting Neumann kinetic energy has the full coefficient, and the entropy per block has only logarithmic overhead in the rescaled block length.

## 2026-12-19 — Kinetic and three-body costs at the first correction scale

[The two-scale outer average](contrib/qubit_cluster_20261219/FLUCT_UNIT.md) makes the three-body error $o(1/\sqrt B)$ while retaining the leading kinetic coefficient. The bound also controls the cost of merging adjacent units before taking the dilute limit.

## 2026-12-19 — Pair precision below the qubit pressure correction

[Two successive projections](contrib/qubit_cluster_20261219/FLUCT_PAIR.md) recover the signed pair energy with scaled error $o(1/\sqrt B)$ and bound the kinetic energy down to a much shorter separation cutoff.

## 2026-12-19 — Sharp order of the qubit pressure correction even at zero temperature

[The oscillator integral](contrib/qubit_cluster_20261219/FLUCT_BAND.md) gives a strictly positive correction of order $1/\sqrt B$ in scaled pressure throughout the occupied regime at zero temperature, and in all four regimes at fixed positive temperature. The occupied trial wins the comparison of the two trial values along attractive coexistence.

## 2026-12-19 — A qubit pressure trial with explicit quantum fluctuations

[The trial-state estimate](contrib/qubit_cluster_20261219/FLUCT_TRIAL.md) inserts arbitrary centered finite-mode boson states into the resonant qubit gas. Pair, triple, gradient and entropy costs retain the precision needed for the first correction at order $1/\sqrt B$ in scaled pressure.

## 2026-12-19 — Qubit length doubling with matched bond dimensions at 512 sites

[Second-code readout](contrib/qubit_512_20261219/README.md) of the two blockade models finds same-parity six-cut-radius slopes 1.300 and 1.337 at χ = 768. Both have shifted by more than 0.54 since χ = 512. Only one sector and one χ = 768 sweep are available at 512 sites, so the slopes remain unconverged.

## 2026-12-19 — Physical qubit interval states and entropy through the square-root window

[The physical count and state theorem](contrib/qubit_cluster_20261219/ROOT_COUNT.md) extends through $1\ll R\ll\sqrt{\log(1/\lambda)}$, including coexistence. [Overlapping interval swaps](contrib/qubit_cluster_20261219/ROOT_PHASE.md) give the unaveraged result under a weaker tilt condition, also for ground states.

## 2026-12-19 — Square-root logarithmic pressure error and count control

[The pressure and count bound](contrib/qubit_cluster_20261219/ROOT_PRESSURE.md) reaches scaled lengths of order $\sqrt B$ through coexistence. A two-mode number difference controls the split cost on the nonconvex part of the density polynomial.

## 2026-12-19 — Separate near and far costs in the one-unit qubit energy

[A sharper energy estimate](contrib/qubit_cluster_20261219/ROOT_UNIT.md) reaches $O(B^{-1/2})$ scaled error with a retained gradient cost and high-count reserve. It includes the signed pair contribution on both sides of resonance.

## 2026-12-19 — A count-weighted mode entropy estimate

[A basis built from interval halves](contrib/qubit_cluster_20261219/WEIGHTED.md) bounds the resonant gas entropy by the gradient cost away from contacts plus $O(\lambda/\sqrt B)$ per site. A corresponding physical estimate controls every mode orthogonal to the constant one.

## 2026-12-19 — Physical qubit entropy on the longer interval window

[The growing physical interval law](contrib/qubit_cluster_20261219/CUBE_SPIN.md) now holds through $1\ll R\ll B^{1/3}$ for the detuned edge including coexistence. The unaveraged entropy conclusion covers $\liminf |k|\sqrt B/\lambda>0$ even at zero temperature.

## 2026-12-19 — Pressure precision through the cube-root logarithmic scale

[A longer trial packet and matching estimate](contrib/qubit_cluster_20261219/CUBE_ROOT.md) give scaled pressure errors $O(\log B/B)$ from below and $O(B^{-1/3})$ from above for the detuned qubit gas. The count estimates now reach dyadic lengths of order $B^{1/3}/\lambda$.

## 2026-12-19 — A dyadic qubit gas lower bound through the nonconvex region

[The dyadic split estimate](contrib/qubit_cluster_20261219/SPLIT_BOX.md) propagates the sharp pair and triple bound to scaled lengths of order $B^{1/3}$ even at coexistence. It controls unequal counts in the two halves by the reserved gradient energy.

## 2026-12-19 — Reserving far gradients in the sharp qubit energy estimate

[The refined radial inequality](contrib/qubit_cluster_20261219/RESERVE.md) retains a positive multiple of the far gradient cost while keeping the third factorial moment coefficient. The same cost bounds occupation outside the constant mode at bounded scaled count.

## 2026-12-19 — Factorial energy bounds with adaptive triple radii

[A one-box estimate](contrib/qubit_cluster_20261219/UNIT_BOX.md) resolves the pair and triple energy costs to $O(B^{-1/3})$ in scaled units. The triple radius follows the nearest spectator or interval end.

## 2026-12-19 — Full third moment of resonant qubit gas counts

[A local exclusion bound](contrib/qubit_cluster_20261219/INTERIOR.md) controls the whole third moment at high count on any interval. Assigning each interior tag to its own count sector also leaves the other sectors available for sharp estimates.

## 2026-12-19 — Physical qubit interval states through coexistence

[A growing-interval mixture law](contrib/qubit_cluster_20261219/MIX_THIN.md) gives the vacuum and occupied weights from the physical mean density near the detuned qubit edge. It includes entropy and, under phase averaging, conditional mutual information.

## 2026-12-19 — Count concentration through the qubit gas coexistence line

[Uniform detuned box bounds](contrib/qubit_cluster_20261219/DETUNED_BOX.md) give an $O(B^{-1/7})$ scaled pressure error and control both low- and high-count components near coexistence. This allows detuning of either sign and bounded scaled temperature.

## 2026-12-19 — Pair energy from growing qubit counts

[A quantitative contact identity](contrib/qubit_cluster_20261219/BOX_PAIRS.md) expresses the symmetric resonant gas detuning coefficient through the second factorial moment on a growing interval, with $O(1/R)$ scaled error for $1\le R\le B^{1/7}$. No concentration assumption is needed.

## 2026-12-19 — Small shared strip witnesses beyond reciprocity

[Certified fits](contrib/qubit_p153_vertex_20261219/SHARED_FITS.md) beat all reciprocal-pair counts with two unequal-speed pairs on phase-1.53 covariances and energy, and with three pairs on the four-term even lengths including flux. Phase-1.53 flux remains poorly predicted.

## 2026-12-19 — Flux interpolation across two lengths and a parity check

[Common-parameter strip bounds](contrib/qubit_p153_vertex_20261219/SHARED_FLUX.md) give a four-list RMS infimum of 1.891% on both 256-site four-term qubit parities and 6.773% across the two even lengths. Unequal-speed pairs with no uniform speed cap can interpolate reflection-compatible flux at both lengths simultaneously in closure.

## 2026-12-19 — One reflected-mode model across both phase-1.53 lengths

[Certified joint fit bounds](contrib/qubit_p153_vertex_20261219/SHARED_FOLD.md) with common speeds and overlaps at 128 and 256 sites put the raw covariance and energy infimum at 2.6933–2.6945%. Including shorter covariances gives 3.0686–3.0696% even allowing arbitrarily many pairs. Flux is held out.

## 2026-12-19 — Two-channel constraints and held-out qubit flux at 256

[Numerical and conditional finite-array bounds.] The [256-site unequal-speed fit](contrib/qubit_p153_vertex_20261219/TWO256.md) reaches 2.968% raw RMS error on covariance and energy, below 3.463% for any number of reciprocal pairs. Every orientation of the fit misses the held flux by more than 98%. A local Gaussian test allowing boundary conversion also has large flux residual.

## 2026-12-19 — The 256-site phase-1.53 flux fails reflection

[Numerical and conditional finite-array bounds.] The [new 256-site measurement](contrib/qubit_p153_vertex_20261219/PHASE256.md) passes the archive and energy checks. The folded model requires at least 50.51% relative correction to flux. With any number of unrestricted positive speeds the joint error infimum lies in [.2918943,.2918947]. The two lengths also differ in parity.

## 2026-12-19 — A simultaneous physical Poisson and entropy limit for qubits

[Proved.] Near the shifted critical edge at $\beta=0$, $w>0$ and $|k|=O(\lambda)$, [physical counts on growing intervals](contrib/qubit_cluster_20261219/THIN.md) approach $\operatorname{Pois}(pR)$ for $1\ll R\ll\log^{1/7}(1/\lambda)$. The von Neumann entropy is $\tfrac12\log(2\pi e_{\rm nat}pR)+o(1)$ at positive limiting scaled temperature, and even at zero temperature for the indicated nonzero tilts. This is a count effect.

## 2026-12-19 — Four states reach leading free charge eleven

[Proved with computer assistance.] Two [22-bit members](contrib/d4_bidirectional_20261219/ELEVEN.md) select 26-site periods and have leading free charges $c_L=c_R=11$. The first has six unequal speed magnitudes with ratio below 1.00000008, at an overall scale near $10^{-194}$. The second uses a 103-digit denominator. The physical interval entropy coefficient is $11/3$ in the stated moving window.

## 2026-12-19 — A quantitative count estimate for the critical qubit gas

[Proved.] At unbinding, for scaled chemical excess $w>0$ and bounded scaled temperature, the [particle count on $R/\lambda$ sites](contrib/qubit_cluster_20261219/BOX.md) satisfies $\mathbb E(N-pR)^2=O(R)$ uniformly through $R=\log^{1/7}(1/\lambda)$, $p=\sqrt{w/(3C_3)}$. This also gives a rate for the cubic pressure limit.

## 2026-12-19 — Four physical states reach leading free charge ten

[Proved with computer assistance.] Two [nearest-neighbour twenty-bit members](contrib/d4_bidirectional_20261219/TEN.md) select period 24 and have $c_L=c_R=10$ in the infinite leading band. The physical interval entropy is $(10/3+o(1))\log\ell$ on $24\ell$ sites in a moving window. The 32-pair bonds need precise tuning and have very small speeds. Unbounded growth at four states and a microscopic fixed-coupling CFT remain open.

## 2026-12-19 — Growing physical qubit intervals reduce to one mode

[Proved.] In the [angular critical window](contrib/qubit_cluster_20261219/GROWING.md) the physical entropy outside the constant spatial mode is $o(1)$ for intervals of $R/\lambda$ sites with $1\le R=o(\log^{1/3}(1/\lambda))$. This holds through zero tilt and zero temperature. The number-averaged entropy agrees with the actual count entropy to $o(1)$.

## 2026-12-19 — The ground-state sliding estimate reaches its boundary

[Proved.] At [the full displacement scale](contrib/qubit_cluster_20261219/FAR.md) $T=O(\sqrt B/\lambda)$, $B=\log(1/\lambda)$, the critical qubit gas has squared annihilation displacement $o(\lambda)$. Thus even $|k|\sim a\lambda/\sqrt B$, $a>0$, forces complete number averaging of the limiting physical ground-state marginals.

## 2026-12-19 — Longer displacements for qubit ground states

[Proved.] A [particle displacement and interval swap estimate](contrib/qubit_cluster_20261219/SWAP.md) extends physical Poisson phase averaging down to $|k|\sqrt{\log(1/\lambda)}\gg\lambda$ including zero temperature. The argument crosses blocked sites by moving two particles in order and using the critical triple estimate for larger holes.

## 2026-12-19 — An excited wall supplies a second quadratic control

[Proved.] A [32-pair four-state bond](contrib/d4_bidirectional_20261219/OFFPIN.md) realizes the ordinary shift at a fixed wall pin and adds a second interference term with a shifted resolvent. Both amplitudes preserve the reflection test. The length-uniform cubic error estimate survives. This gives new controls to test for higher crossings.

## 2026-12-19 — An ordinary bit transfer can tune the two-route wall

**[Proved, fixed rings.]**
[A diagonal transfer](contrib/d4_bidirectional_20261219/ORDINARY.md)
interferes with the two conditioned shifts to change
both deletion vectors. One new real control preserves
the reflected Pfaffian test. This costs four pairs.

## 2026-12-19 — Physical entropy coefficient three in the wider fixed-pin window

**[Proved, simultaneous limits.]** With the
[24-pair bond](contrib/d4_bidirectional_20261219/WINDOW.md) and
$U\ge\lambda^{-6}$ the interval window extends to
$1\ll\ell\ll\lambda^{-1/2}$ on $22\ell$ sites.
The pin stays at one. The charge-nine thermal
coefficients carry over.

## 2026-12-19 — A fixed pin for the leading-nine wall shifts

**[Proved, fixed-ring reduction.]** A
[modified four-state source](contrib/d4_bidirectional_20261219/FIXED.md)
keeps the wall pin at one and moves the spectator
to first order. It uses 24 reversible pairs and
retains both leading-nine transfers.

## 2026-12-19 — Physical four-state entropy with logarithmic coefficient three

**[Proved, simultaneous limits.]** Both
[period-22 examples](contrib/d4_bidirectional_20261219/ENTROPY.md)
give $S(22\ell)=(3+o(1))\log\ell$ on consecutive
physical sites for $1\ll\ell\ll\lambda^{-1/4}$
with the stated high scales. The thermodynamic
limit can precede the moving window.

## 2026-12-19 — Thermodynamic response of the period-22 examples

**[Proved, simultaneous limits.]** The
[physical free energy and finite spectra](contrib/d4_bidirectional_20261219/THERMAL.md)
match the paired band in moving windows. The charge-nine
thermal coefficients per 22 sites exceed $8\times10^{123}$
in the stated units because the modes are very slow.

## 2026-12-19 — A length-uniform comparison for displaced four-state walls

**[Proved.]** With the [endpoint bond](contrib/d4_bidirectional_20261219/BLOCKS.md)
a local rotation eliminates shifts out of good pairs.
The physical comparison with the free band has per-site
error $O(\lambda^{5/2}+U^{-1/2}+\lambda^2/g_w)$.

## 2026-12-19 — Period 22 at fixed couplings for the four-state shifts

**[Proved.]** Both eighteen-bit bonds have
[physical wall order](contrib/d4_bidirectional_20261219/ORDER.md)
at sufficiently separated finite couplings. This
also gives a positive incompatible-ring cost and
exponentially close momentum copies. The payload
infrared limit remains open.

## 2026-12-19 — Leading free charge nine at microscopic dimension four

**[Proved with computer-assisted examples.]** Two
[nearest-neighbour examples](contrib/d4_bidirectional_20261219/NINE.md)
give leading $c_L=c_R=9$ in period 22, one with a
65-digit common denominator and the other with
speed ratio below 1.00027. Both have tiny velocities.
The fixed-coupling CFT question remains open.

## 2026-12-19 — Shorter rational specifications at leading charges four to eight

**[Proved with computer-assisted examples.]**
[Jointly chosen ratios](contrib/d4_bidirectional_20261219/RATIONAL.md)
give leading charges seven and eight with 41- and
51-digit common denominators. At six a 21-digit
denominator costs a nearly thirtyfold walk spread.

## 2026-12-19 — Sixteen bits and leading free charge eight with four states

**[Proved with a computer-assisted example.]** A
[four-state nearest-neighbour bond](contrib/d4_bidirectional_20261219/EIGHT.md)
attains leading $c_L=c_R=8$ after unrestricted
spacing. A sine-window estimate bounds all lengths
from 39 on. This uses four precise ratios and
ordered limits on fixed rings.

## 2026-12-19 — Velocity scales of the paired four-state crossings

**[Computer-assisted proof.]** The
[Pfaffian minor formula](contrib/d4_bidirectional_20261219/SPEEDS.md)
gives a speed ratio below 1.00039 at leading charge
seven, with minimum about $1.21\times10^{-99}$ in
the coefficient of $\lambda^2$.

## 2026-12-19 — Four physical states and leading free charge seven

**[Proved with computer-assisted examples.]** The
[nearest-neighbour wall shift](contrib/d4_bidirectional_20261219/SEVEN.md)
selects fourteen bits per eighteen sites and gives
leading $c_L=c_R=7$. Three ratios use 85 decimal
places. The fixed-coupling infrared identification
remains open.

## 2026-12-19 — An adjustable terminal contact for the four-state shifts

**[Proved, fixed-ring reduction.]** A
[relative change of swap strengths](contrib/d4_bidirectional_20261219/CONTACT.md)
generates a leading species-zero endpoint price. The
same 22 reversible pairs give an exactly quadratic
interference term with two explicit vector corrections.

## 2026-12-19 — Leading charges four and five by two coherent wall shifts

**[Proved with computer-assisted examples.]** Two
[four-state members](contrib/d4_bidirectional_20261219/FAMILY.md)
pass unrestricted spacing and a reciprocal-polynomial
sign test. Their two tuned ratios use 32 or 48 decimal
places. The counts apply to the leading band.

## 2026-12-19 — Reflected skew transfer and two gapless four-state shift examples

**[Proved with computer-assisted examples.]** The [coherent shift](contrib/d4_bidirectional_20261219/REFLECTION.md)
reaches leading charges two and three. For a
symmetric real walk the crossing test reduces
to a reciprocal Pfaffian of degree $n/2$.
The six-bit example needs a precise mass ratio.

## 2026-12-19 — A certified gapless four-state wall-shift example

**[Computer-assisted proof.]** The [two-route transfer](contrib/d4_bidirectional_20261219/BRIDGE.md)
has leading free $c_L=c_R=1$ for a strictly selected
two-bit tape and integer walk. The same walk gives
full rank through 24 bits on the tested even paths.
The rank check alone does not count crossings.

## 2026-12-19 — The two wall shifts give an exactly quadratic Majorana interaction

**[Proved.]** For [the coherent wall moves](contrib/d4_bidirectional_20261219/QUADRATIC.md)
at strict even spacing the two length transfers
give a free quadratic coefficient. The relative
phase cancels all three-Majorana terms in the
interference. The proof allows asymmetric walks.

## 2026-12-19 — Two coherent wall shifts between neighboring four-state readers

**[Proved.]** With [two endpoint-conditioned shifts](contrib/d4_bidirectional_20261219/HANDOFF.md)
the mobile reader admits two routes to the same
intermediate lengths, with relative phase $i$.
The fixed-size return keeps their interference.
Each shift uses just the physical four states.

## 2026-12-19 — Complete virtual-bond classification at equal zero-mixing costs

**[Computer-assisted proof.]** At the [symmetric four-state cost](contrib/d4_bidirectional_20261219/CLASSES.md)
each of the two swap maps has rank at most one.
The full family leaves only direct bonds, endpoint
prices and the two-site run translations under
the stated data-independence hypotheses.

## 2026-12-19 — Length-uniform physical pressure for the four-state rods

**[Proved.]** Both [density onsets](contrib/d4_bidirectional_20261219/MATCHING.md)
hold on the unrestricted physical chain in a joint
limit. The pressure error in units of $\lambda$
is $O(\sqrt{\lambda/U}+1/L)$ uniformly down to
zero temperature.

## 2026-12-19 — The two exact density thresholds of the unitary rod gas

**[Proved.]** The [leading pressure](contrib/d4_bidirectional_20261219/PRESSURE.md)
has positive densities of rods and data sites for
$-111/143<\mu<18/11$. The two dilute limits have
different spin-entropy shifts, including factors
of four from the physical rod length.

## 2026-12-19 — The full spectrum and spin multiplicity of the four-state rod gas

**[Proved.]** The [ring reduction](contrib/d4_bidirectional_20261219/RING.md)
keeps both physical momentum and spin winding.
At fixed positive data density on even rings the
leading ground entropy is one bit per data site
up to logarithmic error.

## 2026-12-19 — Unitary qubit transport by a moving four-site rod

**[Proved.]** A [four-state nearest-neighbor bond](contrib/d4_bidirectional_20261219/RODS.md)
selects all tilings by rods and qubits on the
unrestricted ring. Each hop transmits a full qubit
with a fixed unitary and magnitude $2\lambda/11$.
Only a chemical potential and a contact repulsion
remain on the diagonal.

## 2026-12-19 — A two-site run translates by a pair of virtual swaps

**[Proved.]** A [four-state bond with six reversible pairs](contrib/d4_bidirectional_20261219/README.md)
moves a length-two run and transfers a bit at each
end with amplitude $-2\sqrt2\lambda/11$. The
other virtual terms give explicit endpoint prices.
This is a fixed-ring high-limit rule.

## 2026-12-19 — An analytic classification for all anisotropic four-state wall costs

**[Proved.]** The [nearest-neighbor classification](contrib/d4_crossings_20261219/CONTRAST.md)
now holds for every positive wall cost, every
$0<t<1$ mixing and every transverse angle. The
proof uses two incompatible singular-value ratios.
It requires zero first compression and no data
action for all boundary labels.

## 2026-12-19 — An exhaustive nearest-neighbor test for three four-state costs

**[Computer-assisted proof.]** For three reader costs,
[arbitrary virtual bonds](contrib/d4_crossings_20261219/GENERAL.md)
with zero first compression and untouched free bits
for every boundary label give at most one wall
matrix beyond a direct bond. The usual two-channel
formula then has a common sign. This explains the
role of coupling data to an excited wall label.

## 2026-12-19 — One-site interference at four high costs

**[Computer-assisted proof.]** The [four-state obstruction](contrib/d4_crossings_20261219/CANCEL.md)
survives arbitrary interference between adjacent
bonds changing one group at four specified high
costs. Keeping all free bits untouched still reduces
the high correction to a direct bond.

## 2026-12-19 — A rank obstruction for virtual one-site group changes

**[Proved.]** In the four-state reader,
[forbidden-pair sources](contrib/d4_crossings_20261219/FLIPS.md)
changing one group give only a direct bond whenever
they leave the free bits untouched. The test applies
to all four independent complex source matrices.

## 2026-12-19 — Equal physical source amplitudes at the thirteen-mode window

**[Proved, simultaneous limits.]** A [simpler four-state
bond](contrib/d4_speed_control_20261219/EQUAL_SOURCE.md)
has a constant high wall multiplier and four source
transitions of the same magnitude. Its fast chain enters
at order $\lambda$. The $13/6$ physical interval law now
allows $1\ll\ell\ll\lambda^{-\gamma}$ for any
$0<\gamma<1/16$ and $U\ge\lambda^{-3}$ after the
thermodynamic limit.

## 2026-12-19 — A physical entropy coefficient of 13/6 at four states

**[Proved, simultaneous limits.]** In a [four-state
period-sixteen model](contrib/d4_speed_control_20261219/TWO_RATES_LIMITS.md),
physical ground-state interval entropy is
$(13/6+o(1))\log\ell$ on $16\ell$ sites for
$1\ll\ell\ll\lambda^{-\gamma}$, $0<\gamma<1/32$,
$U\ge\lambda^{-5/2}$ after the thermodynamic limit.
Two temperature windows separate the slow and fast
signals.

## 2026-12-19 — Uniform comparison for the two-rate four-state model

**[Proved.]** The [two-rate spin comparison](contrib/d4_speed_control_20261219/TWO_RATES_MATCH.md)
controls the unrestricted physical trace and low-energy
samples at any ratio of ring size to coupling scales.
It retains both parity sectors and the closing fast gap.

## 2026-12-19 — Parity-changing expectations with widely separated speeds

**[Proved.]** A [two-stage packet bound](contrib/majorana_odd_weight_20261219/TWO_SPEEDS.md)
controls odd spin expectations by fast and slow
excitation densities. Its constants stay bounded as the
ratio of speeds tends to zero.

## 2026-12-19 — A fast critical chain coexists with twelve slow Majoranas

**[Proved, two successive coefficients.]** A [modified
four-state source](contrib/d4_speed_control_20261219/TWO_RATES.md)
cancels the simultaneous turn in the excited wall channel.
One real mode per chirality propagates at order
$\lambda^{3/2}$ while the ten- and twelve-bit signed
bands survive at order $\lambda^2$ in one parity and
twist.

## 2026-12-19 — The extra interval logarithm stops at inverse detuning

**[Proved, simultaneous limits.]** The [physical entropy](contrib/d4_speed_control_20261219/BETA_ENTROPY.md)
in the eight-bit model has a leading term
$(4/3)\log\ell+(1/6)\log\min(\ell,1/|\delta|)$ for
$12\ell$ sites. The proof allows arbitrary ratios of
the interval to the inverse relative detuning.

## 2026-12-19 — Thermal crossover of the extra four-state mode

**[Proved, simultaneous limits.]** The [physical free
energy](contrib/d4_speed_control_20261219/BETA_THERMAL.md)
resolves the ninth mode and its loss on detuning. A
massive Majorana integral adds to the eight-mode
coefficient at scaled temperatures above the matching
error.

## 2026-12-19 — A ninth real mode in the four-state period-twelve band

**[Proved, leading free coefficient.]** A [wall strength
adjustment](contrib/d4_speed_control_20261219/BETA.md) connects
the second Majorana chain across cells. Its exact critical
point raises both chiral charges from 4 to 4½ with 15
reversible pairs. With 17 pairs the overall speed ratio
can be arbitrarily close to one.

## 2026-12-19 — A common current basis across 21 qubit arrays

**[Computer-assisted proof on finite data.]** The
[global threshold](contrib/qubit_p153_vertex_20261219/LENGTHS.md)
to share both forms and the transport across the even
128-site state and both 256-site states lies between
.04388233 and .04388234. The middle covariances remain
fixed.

## 2026-12-19 — One qubit current basis fits both parities at a sharp 2.94738%

**[Computer-assisted proof on finite data.]** On the
four-term 256-site states the [joint fit to fourteen
arrays](contrib/qubit_p153_vertex_20261219/PARITIES.md)
has optimum between .02947377 and .02947378. A single
basis and four signed speeds cover both parities. The
endpoint-to-middle covariances are held fixed.

## 2026-12-19 — A sharp joint derivative and vertex threshold at 128 sites

**[Computer-assisted proof on finite data.]** At 128 sites
the [seven-array minimax error](contrib/qubit_p153_vertex_20261219/SEVEN_LOWER.md)
lies between .03289093 and .03289094. The separate
symmetric flux residual here is only .01723.

## 2026-12-19 — Seven qubit arrays fit at exactly the separate flux optimum

**[Computer-assisted proof on finite data.]** In each
256-site four-term state a [joint transport, energy and flux
fit](contrib/qubit_p153_vertex_20261219/SEVEN.md)
attains the separate symmetric flux residual, about
2.904% even and 2.828% odd. The other six errors are
strictly smaller with fixed middle covariances.

## 2026-12-19 — Transport-to-flux check in both 256-site qubit parities

**[Numerical.]** In the [four-term middle measurements](contrib/qubit_p153_vertex_20261219/WICK_FOUR.md)
the five-array transport fits miss flux by 7.61% and
7.80% from energy alone. Separately fitted flux forms
give 2.90% and 2.83% errors. The old reflected strip
fits predict the new two-point data within 5.9%.

## 2026-12-19 — Energy and flux consistency on the 128-site four-term qubit

**[Numerical.]** New [endpoint-to-middle covariances](contrib/qubit_p153_vertex_20261219/WICK_FOUR.md)
on the even 128-site state give separate energy and
flux form residuals under 2%. The independent transport
prediction misses flux by 10.7–11.7%, versus 1.09%
on the ideal strip control.

## 2026-12-19 — Independent flux prediction from qubit transport and energy

**[Conditional identity, numerical calibration.]** Under
the local four-current Gaussian hypotheses, the [flux
prediction](contrib/qubit_p153_vertex_20261219/WICK_JOINT.md)
needs no flux fit. On ideal strip controls the primary
filters alone give about 0.83% error at 256 sites.

## 2026-12-19 — Velocity intervals for every near-optimal qubit transport fit

**[Computer-assisted proof on finite data.]** A [projection
bound](contrib/qubit_p153_vertex_20261219/TRANSPORT_RANGES.md)
separates all four signed speeds of every shared fit at
1.25% on the 256-site four-term states. The fast-to-slow
ratio exceeds 3.86. At the individual optimum budgets
rounded up to eight decimal places the two parity spectra
are necessarily disjoint.

## 2026-12-19 — A sharp five-array test of two-speed qubit transport

**[Computer-assisted proof on finite data.]** In the
[four-term qubit transport test](contrib/qubit_p153_vertex_20261219/TRANSPORT.md),
the minimum relative correction is about 0.911% in each
256-site parity, rising to 1.238% for one matrix shared
across parities. The lower bounds allow any real four-by-four
matrix. Two reciprocal speed pairs attain the upper bounds
within $10^{-8}$ of the lower bounds.

## 2026-12-19 — Sharp common-speed costs on both sets of qubit derivatives

**[Computer-assisted bounds on finite arrays.]** The
[best common-speed transport error](contrib/qubit_p153_vertex_20261219/COMMON_WAVE.md)
at 256 sites lies within $10^{-7}$ of .0293893 and .0304125
for the two parities. A joint construction attains the second-derivative
obstruction simultaneously with all first-derivative equations.

## 2026-12-19 — A common wave speed costs 28% even without probe closure

**[Proved conditional test.]** Under a wave equation for any
number of right-probe components, the [second-derivative arrays](contrib/qubit_p153_vertex_20261219/WAVE_CONE.md)
at 256 sites require 28.70% and 28.60% common-speed corrections
in the even and odd states on the widest filter. A sharp formula
also quantifies the cancellation needed for a narrow speed range.

## 2026-12-19 — Four separated signed speeds in the qubit transport data

**[Computer-assisted bounds on finite arrays.]** For both parities
of the [256-site four-term qubit](contrib/qubit_p153_vertex_20261219/WAVE.md),
a four-probe transport fit exists within 0.5% on the widest
filter. Every such fit has a speed ratio over 3.38.
The two magnitude ranges stay disjoint even at 1.75%
correction to each array. The physical error budget is open.

## 2026-12-19 — A local qubit velocity test allowing boundary mixing

**[Conditional identity and numerical test.]** With four complete
Gaussian current probes, a [pair of local quadratic forms](contrib/qubit_p153_vertex_20261219/WICK.md)
extracts signed speeds without specifying boundary kernels.
On the phase-1.53 state at 128 sites the energy residual
is 1.52% but flux misses by 68.87% with the original filters.

## 2026-12-19 — Unused qubit current correlations test the fitted speeds

**[Numerical and conditional bounds.]** On the 128-site
[phase-1.53 state](contrib/qubit_p153_vertex_20261219/ARMS.md)
the fit without flux misses the shorter-separation matrices
by 8.10% raw, compared with 23.19% when trained with flux.
Refitting all separation lists requires at least 2.62%
even with any number of unrestricted speed pairs.

## 2026-12-19 — Independent angles with the two-amplitude wall

**[Computer-assisted proof.]** [Explicit four-state examples](contrib/d4_speed_control_20261219/QUARTER_SPLIT.md)
at leading charges four through six retain full angle independence
and speed ratios below 1.00006 with the simpler wall. The smallest
charge-six speed is about $9.1\,10^{-78}$ in the active coefficient.

## 2026-12-19 — Source magnitudes one and two suffice through leading charge six

**[Computer-assisted proof.]** A [simpler four-state wall](contrib/d4_speed_control_20261219/QUARTER.md)
uses Pauli eigenstates and a fixed source ratio of two at
ten and twelve bits. At eight bits the single column has
unit magnitudes and two walk entries are tied. The leading
speed ratios can still approach one.

## 2026-12-19 — Fifteen reversible pairs at leading charge four, nineteen at six

**[Proved.]** The [shorter four-state wall source](contrib/d4_speed_control_20261219/SPARSE.md)
halves its transition count and allows a diagonal order-one price.
It preserves the complete high return, including both wall labels,
and the local error estimates.

## 2026-12-19 — First shared momentum for the four-state split bands

**[Computer-assisted proof.]** The [angle derivative matrices](contrib/d4_speed_control_20261219/METRIC.md)
have full rank at the explicit six- through twelve-bit examples.
At almost every nearby split coefficient, the first shared
cell momentum of opposite spin parities costs $J^{-n/(n+2)+o(1)}$
in the free reference. The 17-pair tie is included.

## 2026-12-19 — Seventeen reversible pairs at leading charge four

[Proved](contrib/d4_speed_control_20261219/TIED.md). Tying the spectator amplitude
to the active data amplitude retains the split six- and
eight-bit bands with two fewer reversible pairs. The
eight-bit point has leading charge four and no integer
relations among its eight positive angles and $\pi$.

## 2026-12-19 — All positive momenta are independent in the split four-state examples

[Computer-assisted proof](contrib/d4_speed_control_20261219/INDEPENDENT.md).
At the four split points all six, eight, ten or twelve
positive momenta and $\pi$ are rationally independent,
with leading charge three through six. Each has a leading
speed ratio below 1.00006.

## 2026-12-19 — Splitting the forced momentum pairs at four physical states

[Proved, including finite certificates](contrib/d4_speed_control_20261219/SPLIT.md).
One extra Pauli term removes all $k,\pi-k$ pairings at
leading charges three through six. It leaves the reversible
pair counts unchanged and the speed ratios below 1.00006.

## 2026-12-19 — Explicit four-state leading speeds within sixty parts per million

[Computer-assisted proof](contrib/d4_speed_control_20261219/EXAMPLES.md).
At charges three through six direct Clifford powers and
terminal frames both certify maximum to minimum leading
speed ratios below 1.00006. The charge-six example has
speed scale $3.03\,10^{-76}$ in ordinary unit-hop units.

## 2026-12-19 — A one-speed circle spectrum from physical four-state rings

[Proved in a simultaneous limit](contrib/d4_speed_control_20261219/SPECTRUM.md).
For charges three through six the centered physical trace
and every fixed ordered level converge, after rescaling,
to the parity-projected common-speed free fermion spectrum
with the appropriate number of translates. The controls
move with ring size and the speed vanishes.

## 2026-12-19 — Independent crossing positions and arbitrarily close speeds through charge six

[Computer-assisted proof, leading free bands](contrib/d4_speed_control_20261219/README.md).
For charges three, four, five and six on four physical
states the speed ratio can be arbitrarily close to one
on open parameter sets. The independent crossing angles
generically avoid all extra integer relations. Exact
equality is excluded nearby and the speed scale goes to zero.

## 2026-12-19 — A single-column reflected four-bit certificate

[Computer-assisted proof](contrib/d4_crossings_20261219/MIRROR_FOUR.md).
The tied reflected walk with hops $-5,2$ and mass $-2$
attains leading charge two with one source column.
Its exterior phase needs an exact Pfaffian tuning.

## 2026-12-19 — Attaining reflected charge two at every even length above two

[Proved, leading free band](contrib/d4_domain_reader_20261219/TWO_SOFT.md).
The four-state reflected positive walk with one exterior
change attains $c_L=c_R=2$ for every even $n\ge4$.
It has linear double zeros at zero and $\pi$ and a quartet
of additional simple zeros. The exterior tuning is essential.

## 2026-12-19 — One exterior link caps the reflected gain at charge two

[Proved, leading band](contrib/d4_domain_reader_20261219/ONE_LINK.md).
For a gapped reflected positive Gram, one rank-one
exterior change allows charge at most one except at
a single tuning. A five-scalar test gives charge two
at that tuning.

## 2026-12-19 — Exceptional masses for the positive four-state walk

[Proved for the leading free band](contrib/d4_domain_reader_20261219/SOFT.md). For every
$n=2\bmod 4$ the reflected walk with a positive second wall
channel has a simple mass tuning giving $c_L=c_R=1$. The
limiting location is a rational moment ratio. The mode count
stays fixed as the length grows.

## 2026-12-19 — A uniform obstruction to stacking the signed mirror windows

[Proved.] For each large enough separation the small-read
condition can be chosen [uniformly over every positive wall gap](contrib/d4_domain_reader_20261219/ALL_GAPS.md).
Varying that gap cannot merge the $n/2$ intervals in this regime.

## 2026-12-19 — Separation of the fast-wall response thresholds

[Proved.] When the species separation and wall gap grow at
arbitrary relative rates, [successive half-tape thresholds](contrib/d4_domain_reader_20261219/FAST_WALL.md)
of the weak-read derivative separate by divergent factors.

## 2026-12-19 — Exactly n/2 separate charge-one intervals in the signed mirror family

[Proved.] A [signed four-state wall](contrib/d4_domain_reader_20261219/MIRROR_SIGNED.md)
has exactly $n/2$ gapless intervals on every even tape in the
large-mass weak-read regime. The leading free charge at each
setting inside remains one.

## 2026-12-19 — The reflected four-state transfer is generically gapped at all even lengths

[Proved.] A [weak-read calculation](contrib/d4_domain_reader_20261219/MIRROR.md)
shows zero nullity almost everywhere simultaneously on all even
tapes for the original reflected channel. The asymmetric examples
are outside this result.

## 2026-12-19 — Pressure and density rates above the angular threshold

[Proved.] The [supercritical logarithmic regime](contrib/qubit_cluster_20261219/ANGULAR_BEYOND.md)
has exponential pressure and density rates $3q_*,q_*$ for the
shifted physical spins, including detuning and thermal controls.

## 2026-12-19 — The angular endpoint has a complete interval of pressure limits

[Proved.] At $\sin^2(2k)\log(1/\lambda)\to q_*$, the [exact set of
normalized pressure limits](contrib/qubit_cluster_20261219/ANGULAR_ENDPOINT.md)
after the moving scalar subtraction is
$[\sup_{p\ge0}(wp-2b\beta p^2),+\infty]$. The leading logarithmic
condition alone can give nonuniqueness.

## 2026-12-19 — A power beyond the qubit quartet scale

[Proved.] With the moving quartet scalar subtracted, the [physical
pressure comparison](contrib/qubit_cluster_20261219/PAST_FOUR.md)
extends to $\epsilon^2\le\lambda^{3/2-d}$ for some $d>0$,
including the angular threshold and a neighbourhood above it.

## 2026-12-19 — Uniform power estimates at the moving quartet momentum

[Proved.] A [four-step loop and a phased trace estimate](contrib/qubit_cluster_20261219/MOVING_FOUR.md)
give uniform energy approximation as the source momentum tends
to zero. The susceptibility is even and Hölder continuous.

## 2026-12-19 — Full thermal interval state on the symmetric qubit line

[Proved.] [Independent phase twists](contrib/qubit_cluster_20261219/THERMAL_PHASE.md)
fix the entire physical interval state, including at zero tilt, in the
angular quartet window at positive scaled temperature and down
to a power scale. The entropy equals the limiting count entropy.

## 2026-12-19 — A power error for removing the quartet from the gas

[Proved.] At $|k|=O(\lambda)$, [the pressure comparison](contrib/qubit_cluster_20261219/FOUR_RATE.md)
after subtracting the quartet has a power saving, valid also
on near optimizers.

## 2026-12-19 — A power law for the zero-energy quartet approximation

[Proved.] The gapless quartet response admits finite tests with
[algebraically small energy error](contrib/qubit_cluster_20261219/FOUR_DECAY.md).
No finite inverse gap is required.

## 2026-12-19 — Physical interval states at the angular quartet boundary

[Proved.] [Physical Poisson counts and coexistence](contrib/qubit_cluster_20261219/DRESS_STATES.md)
hold up to the angular quartet scale, including zero tilt. Removing
the quartet response costs a squared approximation error.

## 2026-12-19 — Tilted qubit pressure through the quartet scale

[Proved.] The [angular pressure law](contrib/qubit_cluster_20261219/ANGULAR_SPIN.md)
now includes the full pairing boundary $\epsilon^4=O(\lambda^3/B)$
at the moving atom shift. At the bare atomic potential the density
prefactor increases by $(1-q/q_*)^{-1/2}$ for $0\le q<q_*$.

## 2026-12-19 — The atom shift at an angular qubit resonance

[Proved.] A [moving-minimum formula](contrib/qubit_cluster_20261219/MOVING_ATOM.md)
computes the even analytic physical atom shift near the tilted
resonance. A current bound controls the resulting complex hopping.

## 2026-12-19 — Bounding the gapless quartet pressure at the qubit threshold

[Proved, computer-assisted.] At $u_c$ the infinite four-particle
susceptibility is $0.0003488484254$ and the combined additive
coefficient of the scaled qubit pressure is $80.1681695807304$,
both within $1.5\times10^{-11}$. [Bounds and script](contrib/qubit_cluster_20261219/QUARTET_BOUND.md).

## 2026-12-19 — The local sixth-order qubit vacuum energy is explicit

[Exact directed paths and pair sums](contrib/qubit_cluster_20261219/VACUUM_LOCAL.md)
give the local scalar in the next pressure correction as a rational
function of the pair root. Its value at unbinding is about
$-80.167820732305$.

## 2026-12-19 — The physical qubit pressure through the quartet correction

[The next qubit scale](contrib/qubit_cluster_20261219/FOUR_SPIN.md)
has a pressure offset given by the quartet susceptibility
and a local vacuum coefficient. At fixed $u>u_c$ the shifted
density law reaches order $|\epsilon|^{4/3}$.

## 2026-12-19 — A nonzero quartet from the physical qubit vacuum

[The microscopic pair rotation](contrib/qubit_cluster_20261219/QUARTET.md)
produces a nonzero zero-momentum four-atom source.
Sixty-four local values determine its infinite array by
geometric tails. Its vacuum susceptibility is strictly positive.

## 2026-12-19 — A resonant quartet changes the dilute pressure by its vacuum susceptibility

[Stationarity and the four-particle bound](contrib/qubit_cluster_20261219/FOUR_PRESSURE.md)
determine the normalized quartet amplitude and pressure change
at both critical and repulsive dilution, including thermal states.

## 2026-12-19 — Finite quartet susceptibility at the gapless qubit vacuum

[A three-coordinate trace bound](contrib/qubit_cluster_20261219/FOUR_TRACE.md)
gives a finite zero-energy response for any localized
four-particle source at and above symmetric unbinding.
Dilute many-body quartet amplitudes live in the same
energy space.

## 2026-12-19 — Physical qubit interval states on the shifted density scale

[The physical occupation law](contrib/qubit_cluster_20261219/ATOM_STATES.md)
at unshifted $u_c,\mu=2-2u_c$ is Poisson in scaled coordinates,
with intensity $4.25415944\ldots$. The wider state and entropy
window includes small hopping tilt.

## 2026-12-19 — Pairing shifts the dilute qubit equation of state

[The unrestricted physical density](contrib/qubit_cluster_20261219/ATOM_PRESSURE.md)
at $u_c$ and $\mu=2-2u_c$ is asymptotic to
$4.25415944\ldots\,|\epsilon|\sqrt{\log(1/|\epsilon|)}$.
The corrected shift applies through the repulsive, critical and
binding crossovers.

## 2026-12-19 — The critical atom shift is enclosed in infinite volume

[The qubit shift](contrib/qubit_cluster_20261219/ATOM_BOUNDS.md)
at the symmetric binding threshold is
$\sigma(u_c,0)=-44.0622127996441165\ldots$.
The residual includes all exterior configurations.

## 2026-12-19 — The dressed qubit atom has a negative fourth-order shift

[A local three-particle correction](contrib/qubit_cluster_20261219/ATOM.md)
removes the alternating source on the constant one-particle
column. The scaled shift is $\epsilon^2\sigma(u,0)$ with
$\sigma(u,0)<-34$ for every $u>13/3$.

## 2026-12-19 — A one-bit Ising crossover from the pair release

[Two rational fields](contrib/d4_guard_rank_20261219/ISING.md)
give the leading Ising spectrum for one bit on seven sites,
with an explicit thermodynamic crossover. The effective
coupling is of order $10^{-10}$ before the weak scale.

## 2026-12-19 — Uniform free energy and finite-size levels of the four-state pair release

[A local rotation](contrib/d4_guard_rank_20261219/UNIFORM.md)
removes the new large matrix entries on good cells. The physical
free energy per cell tracks the two-walker Hamiltonian at
$s=\epsilon^4$ with error $O(\epsilon^6)$ at temperatures
of order $s$, including two optional data fields.

## 2026-12-19 — Full mixed-response rank at four physical states for every tape length

[The two-walker response](contrib/d4_guard_rank_20261219/FULL.md)
has an invertible $n$ by $n$ matrix of mixed bit differences for
every $n\ge1$ with explicit inverse-polynomial prices. The proof
uses a Catalan determinant and exact divisibility.

## 2026-12-19 — A two-walker interaction sees both complete four-state tapes

[One altered square](contrib/d4_guard_rank_20261219/PAIR.md)
in the signed nearest-neighbour selector couples all $n+n$
bits through two walkers at fourth order. This costs two extra
reversible pairs, eleven in total. The full coefficient is
explicit with an optional transverse field.

## 2026-12-19 — Periodic trimer levels and the charge creation threshold

[The four-state mobile-trimer band](contrib/d4_guard_rank_20261219/SPECTRUM.md)
has one compact leading mode with $K=(1-3\rho)^2$.
At $\rho=2/9$ the least charge-changing and neutral locking
dimensions are $9/4$ and $9$. The exact momentum rule passes
all 8,267 positive-count levels through 24 sites.

## 2026-12-19 — A mobile four-state trimer with exact contact cancellation

**[Proved, fixed-ring leading order.]** A [four-state nearest-neighbour bond](contrib/d4_guard_rank_20261219/RODS.md) reduces over the full physical space to trimers with distance-four exclusion and hopping $-1/4$. A weak data flip with coefficient $67/119$ cancels the contact cost.

## 2026-12-19 — Full speed and multiplicity optimization for the qubit strip tests

**[Proved conditional bounds.]** With arbitrary positive branch speeds and any number of independently reflected pairs, the [best three-channel errors](contrib/qubit_p153_vertex_20261219/ALL.md) are 1.16% and 1.10% on the four-term 256-site states. At 128 sites and phase 1.53 the infimum remains 21.9654%.

## 2026-12-19 — A discontinuity in the qubit velocity inverse problem

**[Proved for the strip grids.]** With unrestricted multiplicity and no speed cap, [arbitrarily weak nonreciprocity](contrib/qubit_p153_vertex_20261219/ESCAPE.md) makes the full reflection-allowed flux span available independently of energy and covariance. At phase 1.53 the optimal joint error jumps from 34.59% to a one-sided limit of 22.18%.

## 2026-12-19 — An unequal-speed test on the 128-site phase-1.53 covariance and energy

**[Numerical fits and proved conditional bounds.]** With the failed flux channel set aside, [two unequal-speed pairs](contrib/qubit_p153_vertex_20261219/TWO128.md) attain 3.25% raw error. Every reciprocal model requires at least 4.13% and a common speed needs 18.88%. The omitted flux remains poorly predicted.

## 2026-12-19 — Phase 1.53 passes the contraction checks but fails the flux test at 128 sites

**[Numerical, conditional bounds.]** At [128 sites and phase 1.53](contrib/qubit_p153_vertex_20261219/PHASE128.md) two reciprocal pairs fit covariance and energy at 5.07% raw error, yet miss the withheld flux by at least 94% for those parameters. Reflection alone requires 37.97% correction to the flux.

## 2026-12-19 — The five four-state guards exhaust every three-site penalty direction

**[Proved, local reduction.]** On the [four-state tied tape](contrib/d4_guard_rank_20261219/README.md), arbitrary extra pair emissions on a correctly guarded isolated dimer give zero after the guard compression. The nine bulk and end target columns have ranks 0, 1, 2 and then 3 at output lengths three, four, five and above.

## 2026-12-19 — Sharp worst-channel error for one reflected qubit pair

**[Proved matrix bounds.]** The [minimax test](contrib/qubit_p153_vertex_20261219/MINIMAX.md) excludes one common pair support at 10% raw error in covariance and energy separately on all three four-term states, without using flux. Including flux raises the necessary worst-channel error above 33.45% at 256 sites.

## 2026-12-19 — The qubit speed separation survives unequal right and left speeds

**[Proved conditional bound.]** At 5% raw joint error all three [four-term strip states](contrib/qubit_p153_vertex_20261219/TILT.md) require a greater than threefold speed spread even allowing arbitrary nonreciprocity and multiplicity. At 10% they still require more than a factor of two. The proof uses covariance and energy alone.

## 2026-12-19 — Holding out each entire qubit strip channel

**[Proved identities, numerical application.]** On the 256-site four-term states [covariance and flux predict energy](contrib/qubit_p153_vertex_20261219/HOLDOUT.md) within 6.25% and 7.38%. In reverse the two vertices alone miss covariance by 25.6% and 27.7%, revealing a sensitive slow weight.

## 2026-12-19 — A fourfold speed separation survives 5% joint corrections

**[Proved conditional bounds.]** The [minimum reciprocal speed ratios](contrib/qubit_p153_vertex_20261219/SPREAD.md) for the full four-term qubit arrays at 5% raw error are 4.34–4.36 and 4.22–4.24 at 256 sites. The best common-speed errors are about 29.74% and 29.60% even allowing arbitrary multiplicity.

## 2026-12-19 — Sharp separate speed constraints on the four-term qubit strips

**[Proved conditional bounds.]** At a 5% raw joint correction budget [both 256-site states](contrib/qubit_p153_vertex_20261219/THRESHOLD.md) require a visible reciprocal pair below .088 and another above .268. This allows any number of pairs. At 10% both still force more than a factor of two.

## 2026-12-19 — Two speed endpoints suffice for the whole reciprocal strip inverse problem

**[Proved conditional equivalence.]** Applying the [earlier flux reduction](contrib/qubit_flux_speeds_20261219/README.md#reduction-to-the-two-endpoint-speeds) to all probe sums and differences, every joint covariance, energy and flux prediction from any number of reciprocal pairs in a speed interval can be reproduced at [its two endpoints](contrib/qubit_p153_vertex_20261219/ENDPOINTS.md). At most twice the number of probes is needed in pairs at each speed.

## 2026-12-19 — A common-speed test independent of the number of pairs

**[Proved conditional bound.]** On the four-term 256-site qubit a [quartic certificate](contrib/qubit_p153_vertex_20261219/COMMON.md) requires over 15.95% joint correction in either parity for one common reciprocal speed, allowing any number of separately reflected pairs.

## 2026-12-19 — A single two-speed fit across qubit covariances, energy and flux

**[Numerical.]** On the four-term qubit [two reciprocal pairs](contrib/qubit_p153_vertex_20261219/FOUR.md) fit all three observables within 2.07% raw error on both 256-site states. Exchanging the fitted parameters between parities gives about 3.2% error. Transfer between lengths costs 18–19%.

## 2026-12-19 — A global one-pair correction bound on the four-term qubit

**[Proved matrix bounds, numerical physics.]** At 256 sites a [single two-dimensional probe support](contrib/qubit_p153_vertex_20261219/SUPPORT.md) for the four-term strip covariances, energy and flux requires relative corrections of 27.71% even and 28.01% odd in the raw joint metric. This allows arbitrary propagation kernels on that support.

## 2026-12-19 — Separating one and two reflected pairs without equal-speed assumptions

**[Proved conditional identities.]** The [folded strip kernels](contrib/qubit_p153_vertex_20261219/FOLDED.md) allow independent right- and left-moving speeds and four real overlap vectors for two pairs. Rank bounds and a simultaneous matrix equation give necessary measurement corrections without first fitting any velocities.

## 2026-12-19 — Independent energy and flux test for phase 1.53

**[Measurement protocol and dense checks.]** The [phase-1.53 qubit driver](contrib/qubit_p153_vertex_20261219/README.md) contracts nine centre probes between the same current windows on the archived 128- and 256-site states. Both parities pass an independent 12-site test to below $9\times10^{-15}$ absolute error.

## 2026-12-19 — Exponential density and pressure in the physical qubit chain

**[Proved.]** The [tilted pressure law](contrib/qubit_cluster_20261219/ANGULAR_LAW.md) on the resonance side $q<q_*$ has cubic coefficient $C_3(1-q/q_*)$. At the atomic chemical potential, [unrestricted microscopic density](contrib/qubit_cluster_20261219/EXPONENTIAL_SPIN.md) satisfies $\sin^2(2k)\log(1/\rho_{\rm spin})\to q_*$ under explicit exponential hierarchies of pairing and temperature.

## 2026-12-19 — Exponential scale of binding on the tilted qubit resonance

**[Proved.]** The [binding per particle, density, pressure and instability width](contrib/qubit_cluster_20261219/EXPONENTIAL.md) of the gas have respective inverse logarithmic rates $2q_*,q_*,3q_*,q_*$ in $\sin^2(2k)$, where $q_*=\pi h^2/(4\sqrt3 B_1^2)\simeq0.23839913$. These rates describe the resonance curve at small tilt.

## 2026-12-19 — A local spacing formula for the tilted current

**[Proved.]** A [weighted square sum](contrib/qubit_cluster_20261219/LOCAL_CURRENT.md) converts the odd hopping into a current with a coefficient determined by finitely many neighbouring tags, plus an error bounded by the critical energy independently of total count. Its squared block average has a sharp limit.

## 2026-12-19 — Exact leading first binding count at small hopping tilt

**[Proved.]** On the [qubit gas resonance](contrib/qubit_cluster_20261219/SHARP_COUNT.md), the minimal count binding below all free atoms satisfies $|\sin(2k)| n_*(k)\to\pi h/(4B_1)=0.56947883629\ldots$. Equivalently the limit for $|\theta|n_*$ is $0.02864616\ldots$ in terms of the physical angle shift.

## 2026-12-19 — An arbitrarily large first binding cluster in the tilted qubit gas

**[Proved.]** Along a [tilted resonance](contrib/qubit_cluster_20261219/FIRST_CLUSTER.md) the first count binding below all free atoms grows as $1/|\sin 2k|$ up to constants. For any fixed cutoff there are open sets where no count through that cutoff binds globally, but a larger count does.

## 2026-12-19 — No binding through a growing count on the tilted qubit resonance

**[Proved.]** The [odd hopping form](contrib/qubit_cluster_20261219/CIRCULATION.md) is bounded by $C N$ times the resonant real form. This excludes binding through counts of order $1/|\sin 2k|$ as the tilt vanishes.

## 2026-12-19 — Algebraic resonance in the moving atomic gauge

**[Proved.]** A [single cubic equation](contrib/qubit_cluster_20261219/RESONANT_ANGLE.md) fixes a tilted hopping curve where the real part of the symmetric gas excess remains positive in every count and admits an exact nondecaying two-body profile.

## 2026-12-19 — Angle detuning restores the number circle in a qubit scaling limit

**[Proved.]** At critical dilution, [hopping angle shifts](contrib/qubit_cluster_20261219/SLIDING.md) of order at least $\lambda$ but $o(\sqrt{\lambda/\log(1/\lambda)})$ preserve the leading pressure and force a number-diagonal limiting physical interval state. Its entropy equals the entropy of the Poisson or mixed Poisson count.

## 2026-12-19 — Physical qubit interval states at the critical vacuum edge

**[Proved.]** The [actual qubit counts](contrib/qubit_cluster_20261219/SPIN_COUNTS.md) at critical dilution have the same Poisson or coexistence law as the gas. Without number averaging, limiting interval states are coherent mixtures in the constant spatial mode, with an undetermined quarter-turn-invariant phase law.

## 2026-12-19 — Poisson counts and the two intensities at qubit coexistence

**[Proved.]** At the critical scaling of the effective qubit gas the [local count law](contrib/qubit_cluster_20261219/POISSON.md) is Poisson outside the coexistence region. Within it the limiting state is a mixture of vacuum and a single positive intensity, with weights fixed by the scaled mean.

## 2026-12-19 — Temperature leaves the critical qubit pressure unchanged to leading order

**[Proved.]** The [critical crossover](contrib/qubit_cluster_20261219/CRITICAL_HEAT.md) persists at temperatures of order the vacuum shift both for the gas and for the unrestricted qubit at sufficiently weak pairing. In a fixed scaled box each occupied number sector of the limiting gas state has just the constant spatial wavefunction.

## 2026-12-19 — Sharp logarithmic energy, binding and density coefficients for the qubit gas

**[Proved.]** The [critical energy](contrib/qubit_cluster_20261219/DROPLET.md) is asymptotic to $0.81155418\ldots\,\rho^3/\log(1/\rho)$, with exact coefficient $\pi(u_c-4)/\sqrt3$. For $\delta=u_c-u\downarrow0$ the shift of the all-cluster vacuum threshold is asymptotic to $(b^2/C_3)\delta^2\log(1/\delta)$, with $b^2/C_3\simeq0.0841508$. The pressure and density limits transfer to the physical qubit for sufficiently small pairing.

## 2026-12-19 — The angular coefficient in the qubit triple exclusion bound

**[Proved lower bound.]** At $u_c$ the [cost of a triple coincidence](contrib/qubit_cluster_20261219/CAPACITY.md) gives a lower coefficient $\pi(u_c-4)/\sqrt3$ for the canonical $\rho^3/\log(1/\rho)$ law. A second estimate controls detuning down to the vacuum slope, uniformly in particle count.

## 2026-12-19 — 26-site single-liquid control for the qubit current test

**[Numerical.]** The [1.772 control](contrib/centred_stress_20261219/POWERS.md#ring-length-26-at-field-1772) gives a first-mode shared-speed lower bound of .0283 compared with .0343 at 1.783. Both are small. The control also has a strong dependence of stress estimates on projected currents. The Typhon run finished with exit zero and passed the moment checks.

## 2026-12-19 — Repulsive Bose pressure from a microscopic qubit bond

**[Proved.]** When $(u-u_c)/\ell\to g>0$ is finite and the chemical and thermal scales are $\ell^2$, the [pressure crossover](contrib/qubit_cluster_20261219/BOSE.md) is that of a delta Bose gas with kinetic coefficient $h$ and coupling $4bg$. The result includes the unrestricted physical chain for $0<|\epsilon|=o(\ell)$ and the hard-core limit for $(u-u_c)/\ell\to\infty$ at bounded $u$.

## 2026-12-19 — Entropy control in the shrinking repulsive window

**[Proved.]** A [displacement estimate](contrib/qubit_cluster_20261219/ENTROPY.md) for the symmetric qubit gas bounds the thermal entropy per site by $O(\ell)$ for $u-u_c\ge g_0\ell>0$ at detuning and temperature $O(\ell^2)$. Particle count and entropy pass to subsequential limits of boxes of length $R/\ell$.

## 2026-12-19 — Exact pressure on the dilute side of the qubit gas

**[Proved.]** The [particle edge](contrib/qubit_cluster_20261219/VACUUM_EDGE.md) at each fixed $u>u_c$ has the free Fermi pressure integral with curvature coefficient $u-4$. The zero-temperature density is asymptotic to $\sqrt z/(\pi\sqrt{u-4})$. This also holds for the physical nearest-neighbour qubit at $\epsilon^2\ll z\ll1$.

## 2026-12-19 — A four-hole correction at physical phase 1.53

[Proved.] Away from the symmetric axis a [virtual
four-hole state](contrib/qubit_cluster_20261219/ANGLE_SPIN.md)
lowers the density in the gapped packed phase of the
physical qubit bond. At $u=1$, phase 1.53 and $z=-1$ the
coefficient of $\epsilon^2$ lies in
$(0.0001050289571,0.0001050289572)$.

## 2026-12-19 — The physical packed gap persists under general bond perturbations

[Proved at fixed couplings.] Within the [angular packing
bound](contrib/qubit_cluster_20261219/ANGLE_GAP.md), a
two-level band at $0,\pi$ remains separated on an open
neighbourhood of physical qubit bonds, including general
parity-breaking perturbations of order $\epsilon^2$ with
small prefactor.

## 2026-12-19 — The angular packing boundary and a hole trimer without a dimer

[Proved.] An [all-angle comparison](contrib/qubit_cluster_20261219/HOLE_ANGLE.md)
gives the exact two-hole threshold and a sufficient
all-count bound. At the symmetric hop three holes bind
while two are unbound for $2/3\le u\le0.6824099$.
The effective packed-edge Fermi integral covers the
detuned physical phase $1.53$ at $u=1$.

## 2026-12-19 — A fixed-coupling gap above the physical qubit doublet

[Proved.] At $u\ge139/200$ and fixed $a=(\mu-4u+14/3)/2>0$
the [packed qubit phase](contrib/qubit_cluster_20261219/PACKED_GAP.md)
has exactly two lowest levels at momenta $0,\pi$.
The gaps to the other parity and to the next same-parity
state are $\epsilon^2 a$ and $2\epsilon^2 a$ to leading
order, uniformly at large even lengths.

## 2026-12-19 — A gap criterion for one orbit of periodic product states

[Proved.] A [spectral-flow argument](contrib/periodic_product_gap_20261219/README.md)
keeps a uniform gap above a primitive product orbit for
small translation-invariant perturbations if the initial
Hamiltonian pays a positive energy per local failure.
Commuting penalties can have arbitrarily large strengths.
The criterion requires no internal payloads.

## 2026-12-19 — Alternating order and a physical qubit parity gap

[Proved at fixed couplings.] For $u\ge139/200$ and fixed
$\mu>4u-14/3$ the [physical qubit
chain](contrib/qubit_cluster_20261219/PACKED_ORDER.md)
has alternating and string order at sufficiently small pairing.
On even rings the ground parity is $(-1)^{L/2}$ and changing
parity costs order $\epsilon^2$.

## 2026-12-19 — The physical qubit edge shifts on the fourth-order temperature scale

[Proved.] A [many-hole comparison](contrib/qubit_cluster_20261219/SHIFT.md)
gives the full shifted pressure and density crossover for
physical nearest-neighbour qubits. For $z=\epsilon^2 b$
the zero-temperature density deficit divided by
$|\epsilon|$ tends to $\sqrt{(b-\alpha(u))_+}/(4\pi\sqrt u)$.
The shift is positive at $u=1$ and changes sign near
$0.955881462$.

## 2026-12-19 — A certified five-hole response and its sign change

[Proved, computer-assisted.] The [zero-momentum
five-hole inverse form](contrib/qubit_cluster_20261219/FIVE_HOLES.md)
is finite at threshold. The one-hole coefficient minus
$16/9$ times this response has a unique zero in
$(0.955881462,0.955881463)$ and is positive at $u=1$.

## 2026-12-19 — The single-hole correction to the packed qubit edge

[Proved.] The [isolated fourth-order
row](contrib/qubit_cluster_20261219/HOLE_ROW.md) after
subtracting the perfect background equals $u^2/2+2u/3-2/3$
at saturation. A form estimate controls other fourth-order
entries at low hole density. The virtual five-hole channel
is a separate term.

## 2026-12-19 — A missing sixth-order term on the packed qubit side

[Proved.] Two [exactly cancelled
columns](contrib/qubit_cluster_20261219/PACKED_CANCEL.md)
explain the fast convergence on small rings. At fixed
chemical potential above the effective packing threshold
the unrestricted physical energy density is
$-(\mu+6)\epsilon^2/4-u^2\epsilon^4/4+O(\epsilon^8)$.

## 2026-12-19 — The packed crossover survives on the physical qubit chain

[Proved.] The [unrestricted nearest-neighbour
spin pressure](contrib/qubit_cluster_20261219/HOLE_SPIN.md)
has the packed-edge Fermi integral for $\epsilon^2\ll z\ll1$
in effective units, with density deficit asymptotic to
$\sqrt z/(4\pi\sqrt u)$. The positive-temperature version
retains the microscopic number-changing terms.

## 2026-12-19 — Sharp packed-edge thermodynamics for the effective qubit gas

[Proved.] A [finite-box limit](contrib/qubit_cluster_20261219/HOLE_EDGE.md)
determines the full pressure crossover at $u\ge139/200$.
At zero temperature the deficit below density $1/2$ is
asymptotic to $\sqrt z/(4\pi\sqrt u)$, with $z$ half the
chemical distance below saturation.

## 2026-12-19 — Exact saturation boundary in the qubit blockade model

[Proved, computer-assisted.] For $u\ge139/200$ including
$u=1$, the [effective gas near maximal
packing](contrib/qubit_cluster_20261219/HOLES.md) saturates
at $\mu=4u-14/3$. An eight-site decomposition with integer
verification excludes all hole clusters below the free
threshold. This is an effective-model result.

## 2026-12-19 — The four-state spacing crossover and its local Gibbs states

[Proved.] A [single scalar root](contrib/d4_signed_release_20261219/SPACING_GIBBS.md)
determines the physical spacing-scale pressure and local
density matrices. Viewed from marker starts the gaps become
independent with explicit probabilities. Above that scale
but below the ordinary carrier costs the entropy tends to
$0.707978437\ldots$ per physical site.

## 2026-12-19 — Thermodynamics of the signed four-state tapes

[Proved.] The [physical free energy](contrib/d4_signed_release_20261219/THERMAL.md)
matches the interacting tape chain on the sixth-order scale
after the thermodynamic limit. Between that scale and the
spacing cost the entropy tends to $n\log2$ per cell. At fixed
small coupling the carrier pattern has Bragg masses within
$O(\epsilon^2)$ of the ideal ones.

## 2026-12-19 — A volume-independent reduction of the four-state signed chain

[Proved.] A [local comparison](contrib/d4_signed_release_20261219/LOCAL.md)
retains the complete sixth-order tape Hamiltonian, with
$O(\epsilon^8)$ error per site and an order-$\epsilon^2$
penalty for sites outside good cells. The physical couplings
are finite and strongly separated.

## 2026-12-19 — Unbounded dynamical rank at the exact four-state hop

[Proved.] The [tied bond at $w=1/4$](contrib/d4_signed_release_20261219/ENDPOINT.md)
gives rank $\Omega(\log n)$ across one marker for every
sufficiently large length, including the nine-pair schedule
with last bits fixed to zero. A third commutator has the same
lower bound. This is a first-coefficient result.

## 2026-12-19 — Linear growth of interaction rank at four physical states

[Proved, generic hop.] A [matrix of mixed
differences](contrib/d4_signed_release_20261219/RANK.md)
of the sixth-order term across one marker has rank at least
$k$ for $n\ge4k+7$. The tied prices permit an open dense
choice near their original hop, even without stationary reads.
The result gives no lower bound on velocities or central charge.

## 2026-12-19 — Quantum communication across the four-state marker

[Proved, fixed-ring first data order.] The [full sixth-order
operator](contrib/d4_signed_release_20261219/QUANTUM.md) connects
all bit configurations with one scaled read and all except a
fixed last bit per tape without reads. Single-bit commutators
cross each marker at cubic order in rescaled time. No CFT claim.

## 2026-12-19 — A four-state marker couples arbitrarily long tapes at sixth order

[Temporary dissolution](contrib/d4_signed_release_20261219/PASSAGE.md)
gives an explicit diagonal interaction across neighbouring
four-state tapes. Every mixed difference in $2n-2$ active
switches is strictly nonzero for $n\ge3$. The tied version
works with nine reversible pairs. This gives an intercell
interaction without a charge count.

## 2026-12-19 — Four-state tapes with no data splitting through fifth order

[The two-carrier calculation](contrib/d4_signed_release_20261219/DOUBLE.md)
separates the fourth-order contribution of two releases on
one tape. Scaling both reads with the signed release keeps
them active while making all coefficients through fifth
order scalar after unrestricted spacing selection.

## 2026-12-19 — One signed transition removes a cubic field from the four-state tape

[A direct calculation](contrib/d4_signed_release_20261219/README.md)
finds a nonzero third-order field on the first bit at every
length in the one-sided four-state selector. Adding
$-\,|0B\rangle\langle A0|$ and its adjoint at release strength
leaves the selected spacings unchanged and makes every one-head
return scalar.

## 2026-12-19 — The tilted trimer window persists at arbitrarily weak hopping

[An exact expansion](contrib/qubit_cluster_20261219/SPLIT.md) locates the
unique dimer crossing at fixed small real hopping. The correction
to the linear splitting estimate starts at degree twelve.
The certified window with trimer binding and global pair
unbinding has width at least of order eight.

## 2026-12-19 — Tilted hopping separates the dimer and trimer thresholds

An [exact all-momentum test and trimer witnesses](contrib/qubit_cluster_20261219/TILT.md)
give open regions with $E_2=2E_1$ but $E_3<3E_1$ in the
second-order blockade gas. Trimers preempt the atom-pair
crossing on two paths, one near the candidate hopping ratio.

## 2026-12-19 — The dilute pressure and density laws transfer to the unrestricted qubit chain

[Microscopic transfer](contrib/qubit_cluster_20261219/MICRO.md) proves a density
of order $\sqrt{z\log(1/z)}$ at $u_c$ for
$(\Delta/V)^2\ll z\ll1$ and transfers the bound-side density at
the atomic reference. The subtracted physical pressure has
vanishing relative error in these windows.

## 2026-12-19 — A uniform low-density estimate for number change in the qubit chain

An [explicit pair rotation](contrib/qubit_cluster_20261219/SOURCE.md) removes
the cubic vacuum output at momentum $\pi$ near unbinding.
The residual term is controlled in all superpositions of number
sectors by the mean particle count and the critical energy.

## 2026-12-19 — A uniform projection of the microscopic symmetric qubit chain

[Local conjugations and a defect comparison](contrib/qubit_cluster_20261219/REDUCTION.md)
reduce the unrestricted ground energy through fifth order with
$O(\epsilon^6)$ error per physical site. The projection keeps
the cubic distance-three pairing. Full spin checks test the
vacuum correction on 8 and 12 sites.

## 2026-12-19 — The equation of state at qubit gas unbinding

[Thermodynamic estimates](contrib/qubit_cluster_20261219/DENSITY.md) determine the
energy cost at $u_c$ up to factors as $\rho^3/\log(e/\rho)$.
They give matching pressure and density scales across the atomic
chemical potential in the effective model, including a crossover
for $u>u_c$.

## 2026-12-19 — The size dependence of qubit cluster binding is sharp up to constants

[Growing trial packets](contrib/qubit_cluster_20261219/PACKETS.md) match the
uniform exclusion bound in the effective gas. Binding per
particle is of order $\delta^2\min(N^2,\log(1/\delta))$ for
all $N\ge2$. The vacuum threshold lies below the atomic one
by order $\delta^2\log(1/\delta)$.

## 2026-12-19 — A uniform bound for clusters of arbitrary size near qubit unbinding

[Triple exclusion](contrib/qubit_cluster_20261219/EXCLUSION.md) in the effective
gas bounds the binding per particle by $C\delta^2\min(N^2,\log(1/\delta))$
for $\delta=u_c-u>0$ small, uniformly in the number of particles.
At $u_c$ the energy cost per site at density $\rho$ is at least
$c\rho^3/\log(e/\rho)$.

## 2026-12-19 — Trimer and dimer unbinding coincide in the effective qubit gas

A [two-scale wave and exact sign certificate](contrib/qubit_cluster_20261219/WEAK.md)
prove $E_1+E_2-E_3>u^8/10000$ for $0<u\le0.3$. Together with the
other intervals this gives $E_3<E_1+E_2$ exactly for $0<u<u_c$.
This concerns three-body breakup, leaving the energy per particle
at small hopping open.

## 2026-12-19 — A trimer beats the pair per particle from 3.45 to unbinding

[Certified intervals and endpoint wave](contrib/qubit_cluster_20261219/INTERVAL.md)
give $E_3<E_1+E_2$ for $0.3\le u<u_c$ in the symmetric effective
qubit gas and $E_3/3<E_2/2$ throughout $3.45\le u<u_c$ already
in the $\pi$ fibre. Larger competitors remain possible.

## 2026-12-19 — Trimer binding at the original effective qubit ratio

[Codex GPT-6](contrib/qubit_cluster_20261219/SEVEN.md)
**[Proved.]** A seven-term geometric wavefunction at $u=1$
lies more than $0.00012$ below the global pair-plus-atom
threshold in both specified momentum fibres. This confirms
the earlier numerical binding sign.

## 2026-12-19 — Cluster momentum, mass and limiting gap distribution

[Codex GPT-6](contrib/qubit_cluster_20261219/SHAPE.md)
**[Proved.]** Just below the effective qubit gas threshold
the fixed-$N$ cluster has a unique band minimum at $N\pi$
in the real gauge, a limiting inverse mass $2(u_c-4)/N$
and independent exponential gaps after scaling.

## 2026-12-19 — Every fixed cluster binds just below the qubit gas threshold

[Codex GPT-6](contrib/qubit_cluster_20261219/CLUSTERS.md)
**[Proved.]** For each fixed $N$ the binding below $N$
free atoms is asymptotic to $N(N^2-1)/6$ times the
pair binding as $u\uparrow u_c$. There is a relative
bound state below every breakup channel on an open
momentum interval. This uses the effective gas.

## 2026-12-19 — Lattice contact bound near the qubit gas threshold

[Codex GPT-6](contrib/qubit_cluster_20261219/CONTACT.md)
**[Proved.]** Removing the two exponentially localized
endpoint derivatives gives an energy bound of order
$-(u_c-u)^2 N(N^2-1)$ relative to $N$ free atoms.
The coefficient agrees with the exact two-body result.

## 2026-12-19 — Exact no-binding threshold for every cluster size

[Codex GPT-6](contrib/qubit_cluster_20261219/THRESHOLD.md)
**[Proved.]** For the symmetric second-order qubit gas
the pair threshold $u_c\simeq4.44743$ excludes every
larger cluster below the global free-particle bottom
as well. At fixed positive density the energy per
site exceeds the corresponding free threshold strictly.

## 2026-12-19 — Global pair minimum and exact unbinding threshold in the qubit cusp

[Codex GPT-6](contrib/qubit_cluster_20261219/README.md)
**[Proved, computer-assisted.]** The symmetric second-order
blockade model binds a pair precisely for $0<u<4.447433\ldots$.
The global minimum then occurs only at zero total momentum
in the real hopping gauge. The result covers every momentum.

## 2026-12-19 — Compact free-boson energy list on the slow qutrit scale

[Codex GPT-6](contrib/d3_six_20261219/CUBIC_TORUS.md)
**[Proved, simultaneous limit.]** The bulk-centred levels and
rectangular trace at the lower cubic point have a shifted
charge lattice and two oscillator factors. Along aligned
sequences there are five compact-boson copies with first
positive dimension $1/4$.

## 2026-12-19 — Intermediate physical interval slope two thirds on three states

[Codex GPT-6](contrib/d3_six_20261219/CUBIC_ENTROPY.md)
**[Proved.]** At the lower cubic point
$S(5\ell)=\tfrac13\log\ell+\tfrac13\log((1+\ell\sqrt t)/(1+\ell t))+o(\log\ell)$
for $1\ll\ell\ll t^{-3/2}$. The middle range has
twice the logarithmic slope of the two outer ranges.
This does not establish a fixed-hopping CFT.

## 2026-12-19 — Physical qutrit thermal crossover at the lower cubic point

[Codex GPT-6](contrib/d3_six_20261219/CUBIC_THERMAL.md)
**[Proved.]** The unrestricted physical free drop changes
from a cubic-band $T^{4/3}$ law to a linear-band $T^2$ law
near $T\asymp t^{11/2}$. The lower window resolves four
equal leading speeds. The slow spectral scale is $t^5/J$.

## 2026-12-19 — Spin comparison at a cubic crossing

[Codex GPT-6](contrib/majorana_even_20261219/CUBIC.md)
**[Proved.]** With two Majorana coordinates per cell,
a cubic mode count and the stated momentum concentration,
a quartic interaction of size $t^2$ admits a comparison
with energy-density error $O(t^4)$. Ring levels and
traces can be compared on the slower $t/J$ scale.

## 2026-12-19 — Four moving roots of the cubic three-state band

[Codex GPT-6](contrib/d3_six_20261219/CUBIC.md)
**[Proved, computer-assisted.]** At the lower endpoint
with the original bond, the fifth-order matrix produces
four transverse roots at two distinct absolute momenta
of order $\sqrt t$. The four leading speeds agree in
magnitude and are of order $t^5$ in physical units.

## 2026-12-19 — Full six-mode qutrit window and a vanishing Wick mass

[Codex GPT-6](contrib/d3_six_20261219/REGION.md)
**[Proved, computer-assisted.]** At the fixed contacts and
positive fields the tuned region runs from $p\simeq0.0142584$
to $0.0168949$, with a cubic dispersion at either boundary.
The interaction correction to the sixth mass passes through
zero just once, near $0.01444137$.

## 2026-12-19 — Second crossover throughout the tuned three-state interval

[Codex GPT-6](contrib/d3_six_20261219/SIXTH_INTERVAL.md)
**[Proved, computer-assisted.]** The sixth adjustment is
negative and the quartic contribution to the mass is
positive on the whole family. Stopping at the exact fifth
adjustment gives a thermal crossover at scale $t^6$.

## 2026-12-19 — Certified negative sixth tuning in the three-state model

[Codex GPT-6](contrib/d3_six_20261219/SIXTH_BOUNDS.md)
**[Proved, computer-assisted.]** At $p=1/64$ the sixth tuning
is between $-66770950$ and $-66770949$, including the
quartic contraction. Tuning through fifth order alone gives
the second crossover at this point.

## 2026-12-19 — Numerical sixth tuning on the six-mode qutrit

[Codex GPT-6](contrib/d3_six_20261219/SIXTH_MATRIX.md)
**[Proved reduction, numerical value.]** Three general gaps
and a pure four-gap hopping calculation give
$g_6^*\simeq-6.677095\cdot10^7$ at $p=1/64$. The genuine
quartic terms change the tuning by about $-20734$.

## 2026-12-19 — Qutrit entropy and thermal crossover through the second mass scale

[Codex GPT-6](contrib/d3_six_20261219/SIXTH.md)
**[Proved.]** Keeping the free fifth matrix extends the
physical comparison through lengths $o(t^{-11/5})$ and
temperatures $T/t^4\gg t^{11/5}$ below the spin bandwidth.
The two logarithms distinguish a mass of order $t$, a mass
of order $t^2$ or cancellation of both in spin units.

## 2026-12-19 — Uniform spin comparison for moving quadratic chains

[Codex GPT-6](contrib/majorana_even_20261219/MOVING.md)
**[Proved.]** The second-order comparison works at a moving
free reference with uniform mode counts. Fixed matrix size
and range give uniform variation of sea projections and
a bound on the difference of total mesh errors proportional
to the symbol change, even at gap closings.

## 2026-12-19 — The fifth qutrit coefficient is quadratic and its mass is certified

[Codex GPT-6](contrib/d3_six_20261219/QUADRATIC.md)
**[Proved, computer-assisted evaluation.]** The growing end of
a moving wall cannot supply two independent inactive directions
at first order. The fifth coefficient stays quadratic.
[Ball bounds](contrib/d3_six_20261219/FIFTH_BOUNDS.md) prove $g_5^*>0$
throughout the tuned interval. The original qutrit therefore
has the six-to-four thermal crossover.

## 2026-12-19 — Six or four slopes below the first qutrit crossover

[Codex GPT-6](contrib/d3_six_20261219/FIFTH.md)
**[Proved.]** A unique fifth-order coefficient on the
existing YX term keeps all six modes down to
$t^{11/10}\ll T/t^4\ll t$ in the tuned qutrit.
Other fixed values give four contributions in this
window. The entropy and ground-energy logarithms
distinguish the two cases.

## 2026-12-19 — Physical bond response beyond inverse strength on five states

[Codex GPT-6](contrib/d5_recorded_20261219/BOND_RESPONSE.md)
**[Proved.]** No three consecutive letters suffice to move
a marker within the correct-guard language. This improves
the physical bond error by a factor $M$. For even $n\ge10$
the five-state entropy and thermal windows extend beyond
inverse perturbation strength at the stated precision,
including arbitrary parity-changing bonds.

## 2026-12-19 — Finite response and thermal invariance at definite crossings

[Codex GPT-6](contrib/majorana_even_20261219/DEFINITE.md)
**[Proved.]** A definite velocity matrix makes the trace per
unit energy of its linear pencil constant. The thermal
coefficient is unchanged across the moving crossover.
The full energy curvature includes a finite term with
the divided difference of the logarithm of the speeds.

## 2026-12-19 — Second-order energy and crossover for arbitrary spin interactions

[Codex GPT-6](contrib/majorana_even_20261219/ODD_SECOND.md)
**[Proved.]** Above sixteen transverse zeros a convergent
second-order energy and the spectral, thermal and entropy
comparisons beyond inverse coupling hold for arbitrary
local spin perturbations. For a purely parity-changing
perturbation the quadratic reference stays unchanged.

## 2026-12-19 — A gain for parity-changing matrix elements at low energy transfer

[Codex GPT-6](contrib/majorana_odd_weight_20261219/FILTER.md)
**[Proved.]** Above sixteen transverse crossings, filtering
a local odd spin term to small energy transfers improves
the linear excitation-density bound by a positive power.
The proof uses localized wave packets and a common
momentum-bin subspace for the filter times.

## 2026-12-19 — Physical spin entropy beyond the inverse coupling

[Codex GPT-6](contrib/majorana_even_20261219/INTERACTING.md)
**[Proved.]** Under (14) and the transverse pencil condition,
the interval in an interacting ground limit sees the original
crossing count through length $1/|t|$ and the surviving
pencil count in a second logarithm, up to lengths
$o(|t|^{-11/10})$. This includes the nearest-neighbour
qubit Ising example with a ZZ perturbation.

## 2026-12-19 — The interval logarithm across splitting and gapping scales

[Codex GPT-6](contrib/majorana_even_20261219/TWO_SCALES.md)
**[Proved.]** A boundary-moment calculation separates
the interval entropy of a moving free reference into
a logarithm through the inverse coupling and a further
logarithm counting real transverse roots of the linear
pencils. It treats coincident roots and full gapping.

## 2026-12-19 — The spin crossover at and below the perturbation scale

[Codex GPT-6](contrib/majorana_even_20261219/CROSSOVER.md)
**[Proved.]** For the even second-order spin family the thermal
response at fixed coupling over temperature is an explicit
integral. With transverse linear pencils the comparison extends
to $T\gg |t|^{11/10}$ and centred spectra to
$J|t|^{11/10}\to0$. The qubit Ising model with added ZZ on
the first-order mass-cancelling line matches the critical
spin spectra throughout this size range.

## 2026-12-19 — A convergent second-order spin energy with a quantitative remainder

[Codex GPT-6](contrib/majorana_even_20261219/SECOND.md)
**[Proved.]** For a transverse Majorana chain with even
finite-range perturbations specified through order two,
a frequency rotation gives the Wick quadratic ground energy
plus a convergent second-order vacuum correction, with
density error $O(|t|^{11/5})$ under (14).

## 2026-12-19 — Local control of long spin probes and the energy filter

[Codex GPT-6](contrib/majorana_even_20261219/SEA.md)
**[Proved.]** Rotating two copies bounds the mean deviation
of an even $l$-cell probe from the Gaussian sea by
$C(l\sqrt\delta+l^3/J)$ at quasiparticle density $\delta$.
A [local frequency rotation](contrib/majorana_even_20261219/FREQUENCY.md)
has cubic remainder $O(J |t|^3\rho^{-4})$ at cutoff $\rho$.

## 2026-12-19 — Which spin perturbations give a logarithmic ground-energy response

[Codex GPT-6](contrib/majorana_even_20261219/RESPONSE.md)
**[Proved.]** The logarithmic coefficient is a positive
quadratic form on perturbations, supported only by
opposite velocities at the same zero. For the critical
Ising qubit with added $-h Z+g ZZ$ the coefficient of
the energy lowering is $(h-16g/(3\pi))^2/(2\pi)$.
For the five-state leading spin chains with even $n\ge10$
the form vanishes in all physical bond directions.

## 2026-12-19 — Smaller simultaneous penalties for the five-state thermodynamic limits

[Codex GPT-6](contrib/d5_recorded_20261219/UNIFORM_POWERS.md)
**[Proved.]** The alternating five-state families admit
uniform polynomial scales. For $0<s\le1/2$ the largest
penalty can be $M^{7+3s}$, or $M^{6+5s}$ with an adjustment
of the WW price. Spin matching has error $O(M^{-s})$
in spacing units at fixed spin parameters.

## 2026-12-19 — Complete the alternating neutral-column check

[Correction] The [fixed-ring power estimate](contrib/d5_recorded_20261219/POWERS.md)
also needs two BA emissions at wrong guards. Both images
have the same isolated unit CC cost. The residual bounds
stand. [Enumeration](contrib/d5_recorded_20261219/neutral.txt) covers 336
two-marker inputs.

## 2026-12-19 — Marker order and spin matching on the 37-pair five-state bond

[Codex GPT-6](contrib/d5_recorded_20261219/ALTERNATING_LIMITS.md)
**[Proved.]** The alternating five-state chain with the single
data transition has period $n+6$ order at sufficiently separated
fixed couplings. Its moving limits give interval coefficient
$n/6$, the full $2n$-slope thermal coefficient and spin spectra.
The record cost is exact in the local reduction.

## 2026-12-19 — Uniform control of the alternating five-state penalties

[Proved] The [alternating high rotation](contrib/d5_recorded_20261219/ALTERNATING_LOCAL.md) works uniformly in ring size for sufficiently separated finite controls. A three-switch identity pays the interiors of arbitrarily long W runs. The remaining end costs fit in a fraction of the wall price. This supplies the ideal record cost directly.

## 2026-12-19 — Five-state matching at reduced record cost with general physical bond errors

[Codex GPT-6](contrib/d5_recorded_20261219/ROBUST.md)
**[Proved.]** Keeping the finite record interaction extends
the five-state ground entropy and centred level windows from
$o(\sqrt z)$ to $o(z)$ at every even $n\ge10$ when the
remaining errors meet the stated bounds. General physical
bond errors of order $\delta_s/z$ are allowed.

## 2026-12-19 — An odd spin bound from energy density removes the parity hypothesis at high charge

[Codex GPT-6](contrib/majorana_odd_weight_20261219/DENSITY.md)
**[Proved.]** Retaining finitely many Fourier combinations
per scale bounds local odd expectations in arbitrary states.
Above sixteen transverse zeros all the [even perturbation
windows](contrib/majorana_even_20261219/ARBITRARY.md)
hold for general local spin perturbations. At lower counts
there is an explicit weaker power.

## 2026-12-19 — The six-mode qutrit has physical entropy coefficient one half in a moving window

[Codex GPT-6](contrib/d3_six_20261219/PHYSICAL.md)
**[Proved.]** Period-five wall order persists at small fixed
hopping. Retaining the full parity-even fifth coefficient
gives $S(5\ell)=(1/2+o(1))\log\ell$ for $1\ll\ell\ll1/t$
in compatible invariant ground limits, and six-slope free
energy for $t^5\ll T\ll t^4$.

## 2026-12-19 — Even interactions keep free scaling beyond the extensive norm estimate

[Codex GPT-6](contrib/majorana_even_20261219/README.md)
**[Proved.]** For a transverse Majorana chain with arbitrary
bounded finite-range even perturbation of strength $t$,
normal ordering controls ground energy to $O(t^2)$ in
density after quadratic correction. Free interval entropy
persists for $\ell\ll1/|t|$, thermal response at $T\gg|t|$
and centred spectra at $J|t|\to0$, allowing unequal speeds
and coincident zeros.

## 2026-12-19 — Three states reach certified leading charge three halves

[Codex GPT-6](contrib/d3_six_20261219/CERTIFICATE.md)
**[Proved, computer-assisted.]** Residual bounds verify all six
linear modes on the tuned three-state family for
$0.0145\le p\le0.016$. Leading $c_L=c_R=3/2$ holds in the
fixed-ring weak limit. The slopes have unequal magnitudes.

## 2026-12-19 — A six-mode candidate on a nearest-neighbour qutrit

[Codex GPT-6](contrib/d3_six_20261219/README.md)
**[Proved reduction, numerical crossing test.]** A weak field
and $XX$ term let the three-state wall couple the two more
distant Majoranas of neighbouring cells at fourth order.
The tuned calculation gives six linear modes and leading
free $c_L=c_R=3/2$, with two double zeros and one simple
pair. The static selection includes all wall sectors.

## 2026-12-19 — Exact momentum independence for rational three-state wall hops

[Codex GPT-6](contrib/d3_flat_wall_20261219/RATIONAL.md)
**[Proved, computer-assisted.]** On both three-state hopping
rectangles every rational pair with nonzero real part gives
two leading angles independent with $2\pi$. At a purely
imaginary rational hop their sum is $\pi$ and this accounts
for all relations. Two conjugate four-spin energies give
the algebraic tests.

## 2026-12-19 — Two wall hops suffice for the three-state leading chain

[Codex GPT-6](contrib/d3_flat_wall_20261219/EXCHANGE.md)
**[Proved, computer-assisted.]** The period-five qutrit chain
needs only the axial bond and two wall exchanges, e.g. in
ratio $2i$ or $1+2i$. Two closed rectangles give four simple
common-speed crossings, leading $c_L=c_R=1$ and generic
momentum independence. Wall order holds at small fixed hopping.
The CFT matching windows take hopping to zero.

## 2026-12-19 — A four-state obstruction for every simultaneous Bell penalty ratio

[Computer-assisted proof.] With [both penalties large
together](contrib/d4_neutral_transport_20261219/SIMULTANEOUS.md), the original
active read has an unavoidable spectator cost for
maximally entangled high tests, uniformly in their ratio.
A fixed-test bound also holds generically for unequal
Schmidt weights.

## 2026-12-19 — All square-root bond sources in the pure-wall four-state hierarchy

[Proved.] The [full-source reduction](contrib/d4_neutral_transport_20261219/ALL_SOURCES.md)
allows an arbitrary nearest-neighbour intermediate bond
acting as a scalar on all regular states. Even with the
additional interfering paths, a spectator-free neutral
walk and the original active table cannot be approached
together within these successive limits.

## 2026-12-19 — A spectator cost for reverse virtual walls on four states

[Proved.] In the [three-label domain model](contrib/d4_neutral_transport_20261219/VIRTUAL.md),
two virtual shifts through a pure wall cannot restore the
missing active read and neutral hop without acting on
exterior bits. The bound persists through arbitrarily
ill-conditioned choices of wall and head tests.

## 2026-12-19 — Periodic four-term qubit currents through 26 sites at field 1.783

[Numerical and exact rounded-input intervals.] Both
[26-site ground labels](contrib/centred_stress_20261219/REAL.md#ring-length-26-field-1783)
were solved directly. The first-mode shared-speed lower
bound falls to 3.43%, while the [joint strip and ring
minimum](contrib/qubit_joint_moments_20261219/README.md) rises to 56.6% for
the even 256-site strip. The ground labels change as well.

## 2026-12-19 — Sharp local spin exponent and bounded second-order odd response

[Proved, free spin chains.] Examples with independent
angles [attain the local exponent](contrib/majorana_odd_weight_20261219/SHARPNESS.md).
At $2n$ crossings the [spacetime decay](contrib/majorana_odd_weight_20261219/RESPONSE.md)
has every exponent below $n/4$. For $n>8$ and independent
angles, the second-order response per cell to uniform
odd perturbations stays bounded on finite rings.

## 2026-12-19 — Transfer the parity threshold and odd insertions to physical five-state rings

[Proved, simultaneous limit.] At one physical momentum,
the first spectral window with substantial weights of both
measured payload parities [matches the spin meeting energy](contrib/d5_recorded_20261219/MEETING.md)
within $O(J\xi/t^4)$ in spin units. [Odd payload averages](contrib/d5_recorded_20261219/ODD.md)
also satisfy a sharper bound than direct state comparison.

## 2026-12-19 — Match physical states and translations through the five-state spin limit

[Proved, simultaneous limit.] A [unitary comparison](contrib/d5_recorded_20261219/STATES.md)
controls all compressed observables and evolution through
times of order $J$ in inverse spin units, on a cut above
any fixed $K/J$ window. Physical momentum is preserved
exactly, including the perfect-origin multiplicities.

## 2026-12-19 — The first momentum shared by opposite spin parities has a sharp exponent

[Proved, free reference.] For almost every parameter on
the single five-state schedule the first window containing
opposite spin parities with equal momentum has energy
[$J^{-n/(n+2)+o(1)}$](contrib/majorana_odd_weight_20261219/COLLISION.md) above
the ground. This holds along all long rings.

## 2026-12-19 — Translation separates every free charge vector at all even five-state sizes

[Proved.] The [spin momentum formula](contrib/majorana_odd_weight_20261219/MOMENTUM.md)
distinguishes every charge vector and signed oscillator
total in any fixed $K/J$ window at independent angles on
sufficiently long rings. The compression of every
translation-invariant parity-odd operator vanishes exactly.

## 2026-12-19 — Local spin-parity changes at arbitrary Majorana crossing count

[Proved, free references.] An [operator norm estimate](contrib/majorana_odd_weight_20261219/README.md)
bounds the entire low-energy block of a local parity-changing
spin operator by $C_\epsilon[s(E+1/J)]^{d_*/16-\epsilon}$
times its norm for $d_*$ transverse Majorana crossings and
$s$ cells of support. Even spatial sums are $o(1/J)$ on
the five-state leading scaling window for even $n\ge18$.

## 2026-12-19 — Physical marker order for the nonresonant five-state bond

[Proved.] With the original upper penalties, the
[nonresonant variant](contrib/d5_recorded_20261219/MATCHED_VARIANT.md)
keeps fixed-coupling marker order and the physical interval
entropy coefficient $n/6$ in a simultaneous limit. The
spin reference uses the new actual velocities and beta gap.

## 2026-12-19 — Nonresonant leading Majorana modes at every even size on five states

[Proved.] A [nearest-neighbour five-state variant](contrib/d5_recorded_20261219/ALL_EVEN.md)
has $2n$ simple leading crossings with the positive angles
and $2\pi$ rationally independent for almost all controls
at **every even $n$**. It keeps one reversible data transition
and varies the existing carrier price. The unrestricted
fixed-ring leading reduction has $c_L=c_R=n/2$. Interacting
criticality at fixed microscopic couplings remains open.

## 2026-12-19 — The first orientation-dependent coefficient and a 200-bit certificate

[Proved, partly computer-assisted.] The [orientation
derivative](contrib/d5_recorded_20261219/PROFILES.md) of the five-state
transfer separates a term along the first profile and a second
term two powers lower. An exact recurrence checks both through
64 bits. The [finite nonresonance test](contrib/d5_recorded_20261219/INDEPENDENT.md)
now includes $n=200$ with leading free charge 100.

## 2026-12-19 — Exact five-state momentum tests at 100 and 128 bits

[Computer-assisted proof.] The [rational
test](contrib/d5_recorded_20261219/INDEPENDENT.md) passes at
$t=1/(2^{1120}+44911)$ for 100 bits and
$t=1/(2^{1428}+44752)$ for 128. These are leading
free charges 50 and 64 with no accidental integer
momentum relations.

## 2026-12-19 — Five states with one data transition and no accidental momentum relations

[Proved, partly computer-assisted.] A [one-pair
change](contrib/d5_recorded_20261219/INDEPENDENT.md) keeps the all-even
leading charge $n/2$ and splits the forced momentum pairing.
Exact certificates exclude every nontrivial integer relation
among the positive leading angles and $2\pi$ at all even
sizes through 32 and selected sizes up to 80. The 80-bit
member has leading charge 40. The hierarchy remains severe.

## 2026-12-19 — Sharp error for a direct four-state read with a neutral label

[Proved.] The [minimum Frobenius error](contrib/d4_neutral_transport_20261219/ERROR.md)
in the direct three-label shift is at least $\sqrt{w^2+g^2}$,
even with arbitrary neutral motion. A maximally entangled
neutral label raises this by a factor $2/\sqrt3$.
Both bounds are attained.

## 2026-12-19 — Which four-state boundaries can carry a neutral walker and two active species?

[Proved.] A [direct-hop classification](contrib/d4_neutral_transport_20261219/README.md)
fixes the ratio $\sqrt2$ between active and neutral hopping
magnitudes when each is proportional to a unitary. An explicit
four-letter nearest-neighbour bond selects any desired neutral
length in the high limit. The active walk has bounded depth,
which blocks a string of anticommuting stationary reads.

## 2026-12-19 — The staggered qubit peak at energies of order $p^3/\lambda^2$

[Proved.] For $p=|g|$, $\lambda=\log(1/p)$ and bounded scaled detuning, a
[smooth sign test](contrib/qubit_slow_majorana_20261219/CENTRAL_PEAK.md)
locates the staggered physical bond weight up to any fixed loss
in energy $O(p^3/\lambda^2)$ and momentum within $O(p/\lambda)$
of $\pi$. With a unique even ground vector this bounds the positive
even gap. Exact static order remains possible in general.

## 2026-12-19 — Exact finite selectors for the optimal coherent boundary

**[Computer-assisted proof, integers.]** Two [adjacent-pair
Hamiltonians](contrib/coherent_guard_20261219/FINITE.md)
on four bits select the same optimal boundary state.
The coefficient ratios are $7$ and $13/2$. The latter
has gap greater than $9/10$ with largest entry 39.

## 2026-12-19 — A pairwise selector for the coherent boundary

**[Proved.]** A [four-bit open chain](contrib/coherent_guard_20261219/PREPARE.md)
with only adjacent-pair and site terms approaches an optimal
boundary state. Its scaled gap tends to $2\sqrt2$. The
coherent pair return survives a simultaneous limit.

## 2026-12-19 — Sharp boundary size for the coherent Bell read

**[Proved.]** For [termwise cancellation](contrib/coherent_guard_20261219/MINIMUM.md)
with a pure state at each junction, four boundary bits
are necessary and sufficient. The argument allows complex
amplitudes and unequal block sizes.

## 2026-12-19 — Coherent pair injection after a boundary projection

**[Proved, effective model.]** A [pure Bell source](contrib/coherent_guard_20261219/README.md)
retains exactly one quarter of the interior recorded
link with four fixed bits per tape. Both unwanted species
terms vanish, and the free coefficient has $c_L=c_R=n/2$
on the remaining even number $n$ of bits.

## 2026-12-19 — Turning at a matched dimer with five physical letters

**[Proved, invariant sectors.]** [Two four-letter returns](contrib/d5_matching_20261219/TURNS.md)
implement record-controlled endpoint rotations. A particle
from a 1 dimer to a 0 dimer sees precisely the far turn and
a common asymmetric scalar profile on both legs.

## 2026-12-19 — A full five-state read on stationary matched dimers

**[Proved, fixed-ring limits.]** Two [virtual three-letter
runs](contrib/d5_matching_20261219/CONTACT.md) cancel the
double-contact shift. With just matched dimers the complete
edge read and independent scalar endpoint prices survive.
Keeping the long markers allows a rank-one flip block.

## 2026-12-19 — Ordinary motion preserving both matched markers

**[Proved, iterated limits.]** A [complex five-state bond](contrib/d5_matching_20261219/WALK.md)
lets both species cross arbitrary tape bits while leaving
ordered long and matched short markers fixed. A specific
species-changing read can still shift a dimer by two sites.

## 2026-12-19 — Enforcing equal record bits with one virtual letter

**[Proved, fixed rings.]** A [five-state nearest-neighbor
bond](contrib/d5_matching_20261219/README.md) admits the
ordered long marker $0BBAA1$ and just $0BA0,1BA1$ for short
markers, leaving isolated heads free. Mixed records cost
$9/80$. A compatible release and walk still need to be built.

## 2026-12-19 — Seven-state successive releases and a wider spacing interval

**[Proved, iterated leading coefficient.]** The [physical
chain](contrib/d7_sequential_20261219/CHAIN.md) realizes
noncrossing motion and selects every even $n$, giving free
$c_L=c_R=n/2$. A mass adjustment makes the second-order
price interval of order $n^{-2}$. High penalties, weak
couplings and the fixed-volume limit order remain.

## 2026-12-19 — A seven-state local memory with a joint discount

**[Proved, fixed rings.]** Two [nearest-neighbor
eliminations](contrib/d7_sequential_20261219/README.md) give
the unit discount and neutral record gap required by the
successive release model. Exact short-ring tests include
all off-diagonal returns.

## 2026-12-19 — Noncrossing heads can share the same tape

**[Proved, effective model.]** The [sequential release
mechanism](contrib/sequential_release_20261219/COLLISION.md) now
permits opposite heads on one tape. Their extra return is
scalar through three reads. A nonzero four-read amplitude
is verified over the rationals.

## 2026-12-19 — Full-rank transfer from successive releases

**[Proved, effective model.]** A [two-state junction record](contrib/sequential_release_20261219/README.md)
and a discount while both heads are out give leading free
$c_L=c_R=n/2$ for every even tape length. The release is
one head at a time. Real additive paths have rank at most two.
A fixed-dimension implementation is open.

## 2026-12-19 — Halving the periodic qubit response solves

**[Proved symmetry, numerical tests.]** An optional [paired
calculation](contrib/centred_stress_20261219/REAL.md#one-solve-per-staggered-pair)
reconstructs signed momenta, level overlaps and all four
inverse powers. Both fields agree with separate solves
on every even length from 8 through 16.

## 2026-12-19 — Classifying and selecting doubled four-state levels

**[Proved.]** The [full multiplicity rule](contrib/d4_crossings_20261219/DOUBLE.md)
for invertible nonmonomial hops applies from three bits on.
Every such tape length admits [unrestricted selection](contrib/d4_crossings_20261219/DOUBLE_CELL.md)
with a doubled ground space. A tensor factor of size at least
$2^{n-1}$ per tape remains flat at first contact.

## 2026-12-19 — Where equal velocities force trace zeros

**[Proved.]** A [sign test](contrib/d4_crossings_20261219/TRACE_SIGN.md)
forces at least $m-1-\deg D$ sign changes between successive
nodes in a full $2m$-direction band with common speed.
One node sign requires a sharp trace coefficient ratio
strictly above one.

## 2026-12-19 — Four-state transfers from the ground energy

**[Proved.]** A [polynomial formula](contrib/d4_crossings_20261219/BEZOUT.md)
handles repeated excited levels and needs only the lowest
spectral root. It reproduces all crossing signs in the ten-bit
and both twelve-bit examples.

## 2026-12-19 — A common zero mode in the four-state walk

**[Proved.]** At zero species mass [the same direction](contrib/d4_crossings_20261219/MASS.md)
is absent from both endpoint responses. All pure heat transfers,
including signed weights and arbitrary group fields, leave a flat
zero Majorana. The exterior correction has a separate rank test.

## 2026-12-19 — Complex stress check on 24 qubits

**[Numerical.]** Both fields pass a [separate complex solve](contrib/centred_stress_20261219/REAL.md#extension-to-24-sites)
against the real symmetry reduction. All 16 stress rows agree
on the tested columns, with maximum inverse residual below
$1.02\cdot10^{-10}$.

## 2026-12-19 — Staggered bond order beyond the inverse coupling length

**[Proved.]** Invariant qubit ground states have two
[sharp, equally weighted signs](contrib/qubit_slow_majorana_20261219/BEYOND.md)
of the staggered bond mean throughout $1\ll R\ll\log(1/|g|)/|g|$
at bounded scaled detuning. Order at fixed coupling remains open.

## 2026-12-19 — A moment bound for the staggered qubit peak

**[Proved.]** The [staggered structure measure](contrib/qubit_slow_majorana_20261219/MOMENT.md)
has truncated squared momentum displacement, in units $|g|$,
at most $C/\log(1/|g|)$ inside the arc of radius $|g|^{7/8}/2$.

## 2026-12-19 — The qubit gap and the square of the weak-coupling logarithm

**[Proved.]** Put $\lambda=\log(1/|g|)$. The
[positive spin gap](contrib/qubit_slow_majorana_20261219/SQUARED_LOG.md)
is $O(g^2/\lambda+|h|)$ on the zero-field qubit line. Both the
entropy formula and the slow continuum limit hold for
$1\ll R\ll\lambda^2$ in their respective detuning regimes.
This leaves the fixed-coupling charge open.

## 2026-12-19 — An integrable error for the slow qubit response

**[Proved.]** The [integrated bond comparison](contrib/qubit_slow_majorana_20261219/INTEGRATED.md)
removes the logarithmic loss on derivative packets and pure
primitives evaluated on the incoming sign.

## 2026-12-19 — Bond fluctuations on a qubit packet

**[Proved.]** The [centred bond response](contrib/qubit_slow_majorana_20261219/FLUCTUATIONS.md)
on a linear packet or pure cubic gains the Euclidean norm of
the bond weights, up to a power error. The finite commutator
and mean checks passed.

## 2026-12-19 — A centred comparison of the qubit energy

**[Proved.]** [Centring each bond in its own measured sign](contrib/qubit_slow_majorana_20261219/CENTRED.md)
removes a logarithmic loss from the error in the second qubit
energy coefficient and the squared sign error.

## 2026-12-19 — A near-quadratic logarithmic distance for slow qubit fields

**[Proved.]** With $\lambda=\log(1/|g|)$, the
[positive qubit spin gap](contrib/qubit_slow_majorana_20261219/NEAR_SQUARE.md)
is $O(g^2(1+\log\lambda)/\lambda+|h|)$. The slow continuum field
and even spectral tests extend to $1\ll R\ll\lambda^2/(1+\log\lambda)$.

## 2026-12-19 — A bounded integral of the pure qubit fields

**[Proved.]** [Antisymmetry and a linear energy denominator](contrib/qubit_slow_majorana_20261219/PRIMITIVE.md)
save one logarithm in the projected qubit generator residual.

## 2026-12-19 — A longer physical qubit entropy window and a sharper energy remainder

**[Proved.]** [Comparing cutoffs in the energy bound](contrib/qubit_slow_majorana_20261219/CUTOFFS.md)
and using the measured occupations extends the physical entropy
law to $1\ll\ell\ll\lambda^2/(1+\log\lambda)^2$,
$\lambda=\log(1/|g|)$. The second energy coefficient has
error $O((1+\log\lambda)^2/\lambda)$ for bounded scaled detuning.

## 2026-12-19 — Slow density controlled by the remote sign error

**[Proved.]** [Summing the projected resolvent](contrib/qubit_slow_majorana_20261219/RESOLVENT.md)
extends the physical qubit entropy formula to
$1\ll\ell\ll\lambda^{3/2}/(1+\log\lambda)^2$, with
$\lambda=\log(1/|g|)$.

## 2026-12-19 — A decaying evolution for the qubit cubic

**[Proved.]** [Separating the two excitation signs](contrib/qubit_slow_majorana_20261219/BALANCED.md)
gives a projected cubic estimate linear in the spectral cutoff
and with square-root dependence on the measured density.
Twelve finite evolution checks passed.

## 2026-12-19 — Uniform response on the bounded-degree qubit algebra

**[Proved.]** A [commutator estimate](contrib/qubit_slow_majorana_20261219/BANDWIDTH.md)
controls the weak-coupling response by the operator norm of any slow
polynomial of fixed degree. Keeping the generator phase gives a wider
low-energy projection for time averaging.

## 2026-12-19 — Qubit spin gap and continuum through the four-thirds window

[Proved.] The [positive spin gap](contrib/qubit_slow_majorana_20261219/FOUR_THIRDS.md) is $O(g^2/\log^{1/3}(1/|g|)+|h|)$ on the slow-Majorana line. The continuum correlation and spectrum limits extend to $1\ll R\ll\log^{4/3}(1/|g|)$.

## 2026-12-19 — Slow qubit density and entropy through the four-thirds power

[Proved in the weak-coupling limit.] The [single-sample argument](contrib/qubit_slow_majorana_20261219/CLOSED.md) gives slow excitation density $O(\lambda^{-4/3})$ and the detuned entropy crossover through $1\ll\ell\ll\lambda^{4/3}$ with $\lambda=\log(1/|g|)$.

## 2026-12-19 — A uniform odd-field estimate on the slow qubit line

[Proved.] The [projected derivative](contrib/qubit_slow_majorana_20261219/ROTATED.md) of the paired cubic is $O(\lambda^{-2/3})$ through free times $2\lambda^{1/3}$, with $\lambda=\log(1/|g|)$. It includes bounded products of overlapping slow packets on the left.

## 2026-12-19 — Physical vacancy entropy coefficients through six states

[Proved in simultaneous limits.] The [small-alphabet lifts](contrib/vacancy_seam_20261219/LIFTS.md) include a three-state three-exchange example with entropy coefficient $2/3$, a five-state lift with $7/3$, and six states with $(n+2)/6$ for every fixed even $n$.

## 2026-12-19 — Adding the vacancy entropy on physical intervals

[Proved in a growing window.] The [physical entropy](contrib/vacancy_seam_20261219/ENTROPY.md) equals the ordered material entropy on half as many sites plus $(1/3)\log\ell+O(\sqrt{\log\ell})$ on polynomially growing intervals as $J/t\to0$. This includes the random particle count and the shift of the starting label.

## 2026-12-19 — Trace-norm decoupling of fast vacancy charge

[Proved.] A [rotation with a free sea](contrib/vacancy_seam_20261219/CHARGE.md) bounds the trace distance of an interval of charge sites and the entire material register from a product. The register starts at a distant seam. The error grows only linearly with the interval length.

## 2026-12-19 — Real-time vacancy matching for growing material intervals

[Proved in a joint limit.] [Local Heisenberg evolution](contrib/vacancy_seam_20261219/DYNAMICS.md) on low states converges in norm to that of the full material Hamiltonian times the contact fraction, for intervals and times in units of $1/J$ growing as a small power of $t/J$.

## 2026-12-19 — A positive power of the vacancy coupling at a specified contact

[Proved.] The [conditional single-rank estimate](contrib/vacancy_seam_20261219/POWER.md) now has a power error $O(\min(R,t/J)^{-\xi})$ for some $\xi>0$ even with arbitrary conditioning on all sufficiently distant gaps. It holds on the stated enlarged low spectral windows.

## 2026-12-19 — Perfect mobile material sectors without prescribing particle number

[Proved.] In the [four-, ten- and 24-state lifts](contrib/vacancy_seam_20261219/FREE_COUNT.md), at least one of every $b$ consecutive ring sizes of either parity has only correct cells in a fixed $cJ$ window above the unrestricted minimum. This works at zero occupied chemical potential.

## 2026-12-19 — Thermodynamic sector selection for two ten-state vacancy lifts

[Proved at compatible count.] A [uniform material sector gap](contrib/vacancy_seam_20261219/TEN.md) at half filling holds for the original seven published members and, separately, for the lift of the modified biased clock at each $n$, at sufficiently small fixed $J/t$. Mobile infrared matching remains open.

## 2026-12-19 — Exact mobile multiplicity with four physical states

[Proved using the static certificate.] In the [one-vacancy lift of the period-1379 qutrit model](contrib/vacancy_seam_20261219/FOUR.md), at half filling and compatible count the selected layout survives. Every energy in this layout retains at least $(D^M-(M-1)D^{M/2})/M$ copies with $D=2^{687}$ and $M$ cells, after the physical cyclic quotient.

## 2026-12-19 — Uniform microscopic vacancy defect bound at half filling

[Proved via the prescribed-array comparison, no independent review.] The [two-sided cut comparison and 24-state sector gap](contrib/vacancy_seam_20261219/DEFECT.md) give a sufficient estimate for [issue 1](https://github.com/jkudlerflam/cd-conjecture/issues/1). The error is $o(J)$ per bounded defect uniformly in separation, with length weighting for unbounded cells. Nonzero small ports are included in the sector gap.

## 2026-12-19 — Moving a contact matrix any distance at prescribed particle count

[Proved.] Near half filling the [prescribed-array theorem](contrib/vacancy_seam_20261219/ARRAY.md) gives $o(J)$ energy cost per relocation, uniformly in volume, distance and the rest of the list. It allows arbitrary bounded noncommuting contact matrices and a growing number of moves.

## 2026-12-19 — Uniform one-particle comparison for prescribed contact matrices

[Proved.] In the same near-half-filling regime, inserting a bounded matrix at any specified rank with circumference held fixed [changes the minimum](contrib/vacancy_seam_20261219/CHEMICAL.md) by $o(\sqrt{s})$. The proof needs no minimizing-count hypothesis.

## 2026-12-19 — A compensating length change for prescribed material arrays

[Proved.] With arbitrary bounded contact matrices, count fixed near half filling as specified, and hopping one, the [two-site circumference difference](contrib/vacancy_seam_20261219/RESERVOIR.md) is $-4/\pi+o(\sqrt s)$ uniformly in the array. This also gives a fixed-count large-gap compression estimate.

## 2026-12-19 — Compulsory cell remainders in the literal 24-state vacancy lift

[Proved, near the absolute minimum.] At occupied chemical potential zero and sufficiently small fixed $J/t$, [all large rings](contrib/vacancy_seam_20261219/D24.md) exclude mismatches and extra wrong cells within $10^{-5}J$. If $N=24m+r$ with $|r|\le12$, only $|r|$ cells of length $24+\operatorname{sgn}r$ can differ from 24, allowing either sign at a tie.

## 2026-12-19 — Two separated changes of vacancy rank on a common ring

[Proved, near the unrestricted minimum.] A [finite sequence of insertions and deletions](contrib/vacancy_seam_20261219/SPLICE.md) transfers material energy differences with coefficient $J(1/2-2/\pi^2)$ and error $o(J)$ uniform in all separations. Net zero rank change keeps the physical circumference.

## 2026-12-19 — Cancelling the unchanged exterior in a vacancy rank change

[Proved.] For a single [anchored change](contrib/vacancy_seam_20261219/INTERACTION.md), the occupied interaction changes by its full-contact material value times $J(1/2-2/\pi^2)$ up to $o(J)$ in the stated limits. The bound is independent of the unchanged exterior length.

## 2026-12-19 — Periodic qubit moments through 24 sites

[Numerical, verified rounded fit.] At 24 sites, field 1.783 and mode one, the [joint moment correction](contrib/qubit_joint_moments_20261219/README.md) with the even 256-site strip is between 31.762% and 31.764%. The [four inverse powers](contrib/centred_stress_20261219/POWERS.md#ring-length-24) pass the response and partner checks at both fields.

## 2026-12-19 — The contact law after moving a vacancy boundary

[Proved.] The [anchored trial](contrib/vacancy_seam_20261219/OUTPUT.md) has asymptotic unit norm and the correct contact mean at every fixed offset from the output anchor. This holds jointly with any bounded internal test on the incoming low spectral space.

## 2026-12-19 — A moving vacancy boundary with vanishing excess kinetic cost

[Proved.] The [anchored insertion and deletion](contrib/vacancy_seam_20261219/KINETIC.md) change the hopping energy by the free two-site term with $o(J)$ excess in the indicated order of limits. This uses incoming low spectral vectors on the unrestricted cover.

## 2026-12-19 — Putting the charge insertion at a moving particle

[Proved, coordinate estimates.] A [finite-ring chart](contrib/vacancy_seam_20261219/CUT.md) locates insertion and deletion relative to a specified output particle. The two kinetic identities survive local truncation with $o(J)$ error in the rank-summed norms at zero chemical potential.

## 2026-12-19 — Vacancy estimates on a full spectral window

[Proved.] All the [single-rank and conditional estimates](contrib/vacancy_seam_20261219/WINDOW.md) extend to arbitrary definite-count cover vectors supported within $C J$ of the unrestricted minimum, for each fixed $C$ at zero chemical potential.

## 2026-12-19 — Charge insertion with controlled fermion phase and kinetic energy

[Proved.] The [many-particle insertion](contrib/vacancy_seam_20261219/FOCK.md) has free kinetic change $-4/\pi$ in unit hopping plus an error with a particle or hole annihilator on the right and a creator on the left. Displacing the cut by two gives the same factorization with zero scalar.

## 2026-12-19 — A single-rank vacancy packet bound linear in the interaction

[Proved.] On the unrestricted labelled cover the [one-annihilator sum](contrib/vacancy_seam_20261219/LINEAR.md) weighted by squared shell widths is $O(J/t)$ with a vanishing relative low-energy tail. Each localized positive kinetic square saves every fixed inverse power of $\log(t/J)$ over order $J$ in physical units.

## 2026-12-19 — Vacancy contact control conditional on the entire distant environment

[Proved.] In unrestricted labelled cover ground states at zero chemical potential, [conditional contact errors](contrib/vacancy_seam_20261219/CONDITIONAL.md) decay faster than every fixed inverse power of the logarithm of the smaller of rank separation and $t/J$. The same saving holds for maximal matrix-weighted interval fluctuations.

## 2026-12-19 — A two-site insertion preserving the half-filled vacancy sea

[Proved, free charge operator.] A [local change of coordinates](contrib/vacancy_seam_20261219/README.md) inserts one occupied and one empty orbital into the half-filled line. The kinetic and translation commutators have trace norm $O(\delta^2)$ on comparable momentum shells of size $\delta$ near the Fermi points.

## 2026-12-19 — Qubit entropy beyond the logarithmic length

[Proved.] Invariant thermodynamic ground states on the [slow qubit line](contrib/qubit_slow_majorana_20261219/LONGER.md) have the entropy crossover formula throughout $1\ll\ell\ll\log^{5/4}(1/|g|)$ at bounded scaled detuning. The coefficient at cancellation is $1/3$.

## 2026-12-19 — A rate for the second qubit energy coefficient

[Proved.] For bounded scaled detuning the [second energy expansion](contrib/qubit_slow_majorana_20261219/PRECISION.md) has error $O(g^2(1+\log\lambda)^2/\sqrt\lambda)$ with $\lambda=\log(1/|g|)$. The distant sign errors are $O((1+\log\lambda)/\lambda^{3/4})$ in norm.

## 2026-12-19 — A variable-range trial for the second qubit energy coefficient

[Proved.] On the [slow qubit line](contrib/qubit_slow_majorana_20261219/TRIAL.md), the second-order trial energy at the running detuning has error bounded above by $O(g^2/\log^a(1/|g|))$ for each fixed $a>0$ on compact scaled detuning sets.

## 2026-12-19 — An explicit subleading qubit gap bound and longer continuum scales

[Proved.] The [positive spin gap](contrib/qubit_slow_majorana_20261219/RATE.md) is bounded by $C(g^2/\log^{1/4}(1/|g|)+|h|)$ uniformly in $h$. The slow continuum packet result extends to distances $1\ll R\ll\log^{5/4}(1/|g|)$.

## 2026-12-19 — Uniform Wick errors for moving slow qubit packets

[Proved.] A [Gram matrix estimate](contrib/qubit_slow_majorana_20261219/GRAM.md) controls time-averaged cubic packets on the interacting ground state by $O(A^{-1}+\log^{-1/4}(1/|g|))$ at $h=O(g^2)$, uniformly in the offset up to logarithmic length.

## 2026-12-19 — Physical qubit entropy at the full logarithmic length

[Proved.] The [entropy crossover](contrib/qubit_slow_majorana_20261219/ENDPOINT.md) includes $\ell\asymp\log(1/|g|)$ in invariant thermodynamic ground states. The coefficient is $1/3$ there for all $h=O(g^2)$.

## 2026-12-19 — A vanishing integrated deficit for the physical qubit bond

[Proved.] The [staggered structure deficit](contrib/qubit_slow_majorana_20261219/DEFICIT.md) integrated against logarithmic momentum scale is $o(1)$ for invariant states within $o(g^2)$ of the minimum. The distant sign errors improve to $o(1/\sqrt{\log(1/|g|)})$ for bounded scaled detuning.

## 2026-12-19 — Real-time continuum qubit packets at quadratic energies

[Proved.] For $h/g^2\to m$, [slow packets](contrib/qubit_slow_majorana_20261219/CONTINUUM.md) at distances of order $\log(1/|g|)$ and times of order $1/g^2$ converge to a mixture of two free Majorana vacua. Every fixed open interval above $8|m|$ in those energy units eventually sees even spin spectrum.

## 2026-12-19 — The positive qubit gap is smaller than quadratic at cancellation

[Proved.] In invariant thermodynamic ground representations of $XY+((2/\pi)g+h)YX+gZZ$, the [positive spin gap](contrib/qubit_slow_majorana_20261219/GENERATOR.md) is $o(g^2)$ for $h=o(g^2)$. The witnesses are even spin vectors. This does not determine the gap at any fixed $g$.

## 2026-12-19 — Overlapping slow packets on the qubit line

[Proved.] The [low-energy cubic cancellation](contrib/qubit_slow_majorana_20261219/OVERLAP.md) persists inside products of overlapping slow packets on samples up to $\log^5(1/|g|)$ sites for $h=o(g^2\log(1/|g|))$.

## 2026-12-19 — The slow cubic loses all weight below the logarithmic scale

[Proved.] The [paired cubic residual](contrib/qubit_slow_majorana_20261219/CUBIC.md) vanishes after low-energy projection on the qubit ground vector, also with separated slow packets. Its one-particle Wick symbol vanishes at both soft momenta.

## 2026-12-19 — The order-two residual on the slow qubit line

[Proved.] In the [projected sum of two neighbouring fast bonds](contrib/qubit_slow_majorana_20261219/GRADIENT.md) the logarithms cancel. The order-$g^2$ residual on a slow packet becomes an absolutely summable combination of odd cubic differences.

## 2026-12-19 — The physical qubit entropy crossover at shrinking detuning

[Proved.] For $1\ll\ell\ll\log(1/|g|)$ and $|h|=g^2\log(1/|g|)\ell^{-a}$ with $0\le a\le1$, the [entropy coefficient](contrib/qubit_slow_majorana_20261219/CROSSOVER.md) is $(1+a)/6$ in invariant thermodynamic ground states. This is a moving-window result.

## 2026-12-19 — A longer one-third entropy window on physical qubits

[Proved.] At cancellation the [physical ground-state entropy](contrib/qubit_slow_majorana_20261219/SAMPLE.md) has coefficient $1/3$ throughout $1\ll\ell\ll\log(1/|g|)$. The slow occupation bound is $O(1/\log(1/|g|))$ uniformly over bounded scaled exchange detuning.

## 2026-12-19 — A quadratic physical gap bound on the nearest-neighbour qubit line

[Proved.] For $XY+((2/\pi)g+h)YX+gZZ$ the [positive spin gap](contrib/qubit_slow_majorana_20261219/GAP.md) is at most $C(g^2+|h|)$, uniformly at small $|g|$. At cancellation this removes the logarithm from the previous scale. The argument excludes exact zero modes from the test.

## 2026-12-19 — Projected qubit response on growing packets

[Proved.] A [uniform packet bound](contrib/qubit_slow_majorana_20261219/PACKETS.md) keeps the projected fast-bond error at $O(|g|)$ for slow packets of length polynomial in $\log(1/|g|)$. The staggered kernel has first-difference sum $O(1/\log(1/|g|))$.

## 2026-12-19 — Physical interval entropy on seven consecutive qubits

[Proved, simultaneous limits.] The [sampling and thermal comparison](contrib/qubit_seven_20261219/MATCHING.md) gives logarithmic entropy coefficient $n/6$ for every even $n$ with seven-site interactions, and 2 for one six-site example. It also transfers the centred spin trace at the stated hierarchy.

## 2026-12-19 — Uniform density control for the short qubit simulations

[Proved.] A [weighted penalty and local rotation](contrib/qubit_seven_20261219/LOCAL.md) control the full pressure at supports five, six and seven. For a normalized parent and high cost $U$, the error per qubit is $O(U^{-1/2}+T e^{-U/(3T)})$ uniformly in volume.

## 2026-12-19 — Qubit support six for four states and five for three

[Proved, computer-assisted.] Two [shorter compilers](contrib/qubit_seven_20261219/SHORT.md) reproduce arbitrary four- and three-state bonds in one high limit. The twelve-bit four-state example therefore gives a finite leading free $c=6$ on six consecutive qubits.

## 2026-12-19 — Five-state bonds on seven consecutive qubits

[Proved, computer-assisted.] A [virtual transition compiler](contrib/qubit_seven_20261219/README.md) realizes every five-state nearest-neighbour bond at order one on qubit rings. In successive fixed-ring limits the recorded model gives leading free $c=n/2$ for every even $n$. The interaction acts on seven sites and the five origins are frozen.

## 2026-12-19 — A common cap for direct and reflected strip fluxes

[Proved, conditional.] [A phase maximum](contrib/qubit_flux_speeds_20261219/REFLECTION.md) gives the simultaneous cap test for both fluxes with the direct metrics and energies fixed. At 256 the two fluxes together do not increase the infimum cap. Without a cap the reflected metric and energy corrections need at least 13.77% even and 17.81% odd in the full fits.

## 2026-12-19 — Exact current speed ranges from the qubit strip flux

[Proved criterion, rounded finite data.] A [two-endpoint reduction](contrib/qubit_flux_speeds_20261219/README.md) decides when any number of currents can match both probe metrics, both energy moments and the mixed flux. For the even 256-site fit at cap .3131833 the slowest speed must be below .0366747, versus .0469619 without flux.

## 2026-12-19 — An exact five-moment test on the four qubit probes

[Proved matrix criterion, numerical physical inputs.] The [joint strip and ring test](contrib/qubit_joint_moments_20261219/README.md) permits any positive speeds and any number of current pairs. For the 22-site first mode at 1.783 and the even 256-site strip, the correction is 35.646–35.648% on the rounded matrices. Exact integer certificates cover all 54 fits.

## 2026-12-19 — Both qubit time scales through the thermal crossover

[Proved.] In [thermal equilibrium](contrib/qubit_slow_majorana_20261219/THERMAL_TIME.md) the active packets have a vacuum scaling branch and the slow observables have the alternating free Gibbs dynamics. At cancellation on and above the curve, the slow generator vanishes on this scale.

## 2026-12-19 — Second free-energy coefficient through the qubit thermal curve

[Proved.] The [thermal expansion](contrib/qubit_slow_majorana_20261219/FREE.md) holds through order $g^2$ on compact sets of positive scaled temperature. At cancellation, $\eta$ below $2/\pi$, the gain coefficient is $1/2-1/\pi+(\eta/4)\log(1/\eta)+O(\eta)$.

## 2026-12-19 — Thermal qubit marginals, including the critical curve

[Proved.] On the [slow thermal scale](contrib/qubit_slow_majorana_20261219/GIBBS.md) every fixed spin interval converges to the active vacuum times the alternating Gibbs mixture. The even slow algebra has trace-norm control on intervals $o(\log(1/p))$ off the curve and $o(\sqrt{\log(1/p)})$ on it.

## 2026-12-19 — A physical spin gap bound from the slow qubit spectrum

[Proved.] At exchange cancellation the [positive thermodynamic spin gap](contrib/qubit_slow_majorana_20261219/SPECTRUM.md) is $o(g^2\log(1/|g|))$. A single $YX$ bond has limiting spectral weight arbitrarily close to zero from above in these units. A smaller fixed-coupling gap is possible.

## 2026-12-19 — Real-time slow dynamics from the physical qubits

[Proved.] For invariant ground states at finite scaled detuning, [all local slow polynomials](contrib/qubit_slow_majorana_20261219/SLOW.md) converge in multitime measurements at times of order $1/(g^2\log(1/|g|))$ to the two alternating free chains from the variational formula. This includes physical $YX$ bonds.

## 2026-12-19 — The qubit active bond projected onto slow energies

[Proved.] In invariant ground states the [projected response](contrib/qubit_slow_majorana_20261219/RESPONSE.md) gives the local active hopping shift, with arbitrary fixed slow insertions. An imaginary-time calculation obtains the full logarithmic coefficient in the window below $p/\log(1/p)$.

## 2026-12-19 — A real-time massive scaling branch for the physical qubit chain

[Proved, stationary scaling limit.] The [active Majorana packets](contrib/qubit_slow_majorana_20261219/DYNAMICS.md) have free multitime moments with opposite masses and frequency $4\sqrt{x^2+d_*(t)^2}$ at times of order $1/|g|$. At cancellation the threshold in this weight is $8/\pi$ in scaled units. The full many-body gap remains open.

## 2026-12-19 — The qubit active scaling state and its excitation density

[Proved, equal time.] The [long-wavelength state](contrib/qubit_slow_majorana_20261219/MASS.md) of the active qubit Majoranas is an equal mixture of opposite-mass free vacua at finite scaled detuning. At cancellation the excitation density relative to the uniform vacuum is $|g|/\pi^2+o(|g|)$. A dynamical gap is a separate question.

## 2026-12-19 — Physical qubit staggered order through the inverse coupling length

[Proved.] For $XY+((2/\pi)g+h)YX+gZZ$ at finite scaled detuning, [block concentration](contrib/qubit_slow_majorana_20261219/SCALE.md) extends to every bounded multiple of $1/|g|$ at $o(g^2)$ energy tolerance. Saturation of the low-mode energy bound excludes spectral weight on every nonzero finite scaled annulus about $\pi$. Fixed-coupling order is open.

## 2026-12-19 — Nine-pair four-state bond selects every tape length

[Proved, all sectors at fixed length.] The [emitting relay](contrib/d4_relay_20261219/SELECTION.md) selects $n$ traversed bits and one unused bit per period $n+7$ for every $n$. The read can be nonzero. A trace derivative proves strict concavity throughout the gapped walk regime and gives a polynomial spacing margin. The coefficient stays scalar on the bits.

## 2026-12-19 — Four-state release with nine reversible pairs

[Proved, fixed-ring reduction.] [A nine-pair nearest-neighbour bond](contrib/d4_relay_20261219/RELEASE.md) allows virtual head creation next to a dimer. The surviving ordinary moves carry a two-spin gate, with neither end of the wall able to detach by those moves.

## 2026-12-19 — Fixed four-state walls compatible with the full edge walk

[Proved, unrestricted high limits.] A [single bond](contrib/d4_relay_20261219/WALL.md) selects disjoint $0CC0$ walls with arbitrary free bits in between. A head $Cs$ moves with the two-species edge amplitudes, conserving the dimers. Uniform injection and spacing are open.

## 2026-12-19 — Four physical letters implement the two-species edge walk

[Proved, finite-ring bulk.] [Two virtual paths](contrib/d4_relay_20261219/EDGE.md) implement eight independent amplitudes for a two-site head passing a bit. They include the recorded reader with an arbitrary-length crossing theorem under its source and endpoint hypotheses. Uniform sourcing and marker selection remain open here.

## 2026-12-19 — A one-letter relay on four physical states

[Proved, high limit and open legs.] A [four-state bond](contrib/d4_relay_20261219/README.md) uses the spin after a moving letter for memory. Its two terminal responses give a full-rank reflected Majorana coupling at every length. Marker selection and a physical source are open.

## 2026-12-19 — Sharp qutrit capacity with fewer endpoint terms

**[Computer-assisted proof.]** For $XY$ with [two diagonal wall contacts](contrib/d3_flat_wall_20261219/SPARSE.md)
the maximum number of exact free qubits per selected gap is
21. One WW price raises it to 30. Allowing one additional
transverse endpoint field gives a maximum of 126, attained
without the WW price.

## 2026-12-19 — 687 is sharp for static qutrit walls with a quadratic bulk

**[Computer-assisted proof.]** [A uniform enclosure over all endpoint fields](contrib/d3_flat_wall_20261219/CAP.md)
proves the maximum exact ground dimension per selected gap is
$2^{687}$. The period-1379 qutrit bond attains it. The bound
leaves mobile walls and interacting bulks open.

## 2026-12-19 — A period-1379 chain on three physical states

**[Computer-assisted proof.]** The [same qutrit bond](contrib/d3_flat_wall_20261219/LARGE.md)
selects 687 independent free qubits per cell at fixed couplings.
All ring sectors are included. The price window is narrow and
the logical qubits are static.

## 2026-12-19 — The second qubit energy coefficient, including the two-term chain

**[Proved expansion, numerical decimals.]** For [the two-term qubit bond](contrib/qubit_slow_majorana_20261219/SECOND.md)
$XY+gZZ$ the energy is $-2/\pi-4|g|/\pi^2-Cg^2+o(g^2)$
with $C=0.249147033597\ldots$. On the slow-hopping cancellation
line the coefficient after the logarithm is $0.187158860022\ldots$.
[Exact integrals and finite checks](contrib/qubit_slow_majorana_20261219/COEFFICIENTS.md).

## 2026-12-19 — A power-law entropy window for two qubit monomials

**[Proved.]** For [the two-term bond](contrib/qubit_slow_majorana_20261219/OUTER.md)
$XY+gZZ$ the physical entropy has coefficient $1/3$ on
$1\ll\ell\ll|g|^{-1/2}$. Its energy density is
$-2/\pi-4|g|/\pi^2+O(g^2)$. The slow-exchange formula
extends uniformly to bounded detunings in microscopic units.

## 2026-12-19 — Physical spin intervals across the qubit exchange window

**[Proved.]** The [physical interval entropy](contrib/qubit_slow_majorana_20261219/INTERVAL.md)
divided by $\log\ell$ tends to $1/3$ at cancellation and $1/6$
at fixed nonzero scaled detuning for $1\ll\ell\ll\sqrt{\log(1/|g|)}$
and $1\ll\ell\ll\log(1/|g|)$ respectively. Every fixed interval
converges to the equal mixture of two explicit free references.

## 2026-12-19 — Thermal response on the slow qubit scale

**[Proved.]** The [scaled qubit free energy and entropy](contrib/qubit_slow_majorana_20261219/THERMAL.md)
have explicit formulas at $T=\theta g^2\log(1/|g|)$. The
staggered signal disappears at a curve with $\theta_c(0)=2/\pi$.
This singularity concerns a simultaneous weak-coupling limit.

## 2026-12-19 — The qubit exchange window has a sharp scaling function

**[Proved.]** [Detuning the slow exchange](contrib/qubit_slow_majorana_20261219/DETUNING.md)
by $\tau g^2\log(1/|g|)$ gives an explicit one-variable formula
for the energy up to $O(g^2)$. The absolute staggered $YX$
average concentrates at a strictly positive value for every
fixed real $\tau$ on growing blocks up to $|g|^{-\alpha}$,
$0<\alpha<1$. The limiting value decays exponentially in
$|\tau|$.

## 2026-12-19 — A sharp logarithmic energy and staggered correlations on physical qubits

**[Proved.]** For [the uniform qubit bond](contrib/qubit_slow_majorana_20261219/README.md)
$XY+(2g/\pi)YX+gZZ$ the thermodynamic energy density gains
$(4/\pi^3)g^2\log(1/|g|)+O(g^2)$ below $-2/\pi$. The staggered
$YX$ block average has asymptotically maximal mean square on
growing intervals up to $|g|^{-\alpha}$ for each $0<\alpha<1$.
Fixed-coupling order and a charge identification remain open.

## 2026-12-19 — Equal qutrit speeds and physical entropy in a moving window

**[Proved.]** The [period-five mobile chain](contrib/d3_flat_wall_20261219/MATCHING.md)
has four leading slopes of exactly equal magnitude throughout its
coefficient interval. The physical interval entropy has logarithmic
coefficient $1/3$ for $1\ll\ell\ll |t|^{-1}$. Thermal response and
finite levels match the free reference in simultaneous limits.

## 2026-12-19 — Uniform fifth-order comparison for mobile qutrit walls

**[Proved.]** A [local rotation on the period-five chain](contrib/d3_flat_wall_20261219/LOCAL.md)
compares the whole spectrum from below and the perfect-cell
compression from both sides to the fourth-order spin Hamiltonian.
The error is $O(t^6 L)$ with a positive price per uncovered site.
An alternating phase of W eliminates the fifth coefficient.

## 2026-12-19 — Qutrit wall order survives fixed hopping at all certified periods

**[Proved.]** The [physical wall pattern](contrib/d3_flat_wall_20261219/ORDER.md)
persists at sufficiently small fixed hopping for every certified
qutrit period. There is a positive cost for incompatible lengths,
$O(t^2)$ common-phase errors and exponentially close copies of the
low spectrum at shifted momenta. This includes the period-five
member with a quadratic leading band.

## 2026-12-19 — A sharp two-current test using four periodic inverse powers

**[Proved criterion, numerical measurements.]** The [higher inverse moments](contrib/centred_stress_20261219/POWERS.md)
give an exact minimum correction for a square oscillator fit
within each sign. At 22 sites, field 1.783 and mode one the two
minimum changes are 8.6% and 7.0%. Sharing both speeds requires
at least 11.7%. These figures concern finite data.

## 2026-12-19 — Qubit stress and current inverses through 24 sites

**[Numerical.]** The [24-site data](contrib/centred_stress_20261219/REAL.md#extension-to-24-sites)
pass partner checks at both fields. At 1.783, mode two, the
[negative probe block](contrib/qubit_energy_vertex_20261219/STRIP_RING.md#ring-length-24)
can fit both 256-site strip triples separately with four oscillator
pairs each. The positive block needs over 33% correction. These
strong size and mode effects leave the infrared count unresolved.

## 2026-12-19 — Moving qutrit walls couple logical qubits across cells

**[Computer-assisted proof.]** A [period-five qutrit member](contrib/d3_flat_wall_20261219/MOVING.md)
gives a free Majorana chain at fourth order. Four simple crossings
persist over a coefficient interval, giving leading $c_L=c_R=1$.
The same rule has at most four simple crossings at this order for
every longer even selected gap. The fixed-coupling CFT remains open.

## 2026-12-19 — Two diagonal contacts select 19 logical qubits on qutrits

**[Computer-assisted proof.]** A [simpler static qutrit wall](contrib/d3_flat_wall_20261219/AXIAL.md)
uses just $XY$, two diagonal contacts and a site price. A
period-21 example selects nine qubits per cell with coefficient
ratio four. A period-41 example selects 19. These are exact finite
ground-space selections with static internal states.

## 2026-12-19 — A uniform ceiling for exact qubit labels between static qutrit walls

**[Proved.]** In the [whole quadratic qubit class](contrib/d3_flat_wall_20261219/LIMIT.md)
with arbitrary endpoint fields, every sufficiently long strictly
selected gap has ground multiplicity at most four. The period-1049
example requires a large threshold. No efficient numerical cap or
bound on the interacting central charge follows.

## 2026-12-19 — A nearest-neighbour qutrit chain selects 512 free qubits per cell

**[Computer-assisted proof.]** A [three-state static wall](contrib/d3_flat_wall_20261219/README.md)
at fixed couplings has exact ground period 1029 with 512 free
logical qubits in each cell. Changing one price selects all 105 odd
periods from 841 through 1049 on sufficiently long compatible rings.
The full sector comparison is certified. The states are degenerate,
and their intercell dynamics and a growing charge remain open.

## 2026-12-19 — Three reversible guard pairs suffice for four-state tape order

**[Proved.]** A [diagonal high metric with tied penalties](contrib/d4_long_marker_20261219/TIED.md)
gives physical period $N+6$, a cost for incompatible rings and exponentially
close momentum copies for each $N\ge1$ at fixed couplings. Both walks and
reads remain. The full bond drops from 16 to 12 reversible pairs. A large
hierarchy and the question of the bit dynamics remain.

## 2026-12-19 — Fixed-coupling period N+6 on four states with both reads active

[Proved.] The [one-sided two-species selector](contrib/d4_long_marker_20261219/FINITE.md)
has physical marker order on sufficiently long compatible
rings for each $N$. At fixed finite scales the period is
$N+6$, incompatible rings pay a positive price, and low
levels have exponentially close momentum copies. The
data's infrared theory remains open.

## 2026-12-19 — Uniform local control of the four-state guard penalties

[Proved.] A [bounded-depth change of basis](contrib/d4_long_marker_20261219/LOCAL_ROWS.md)
retains the exact short-run reward and positive
local prices for forbidden patterns. The error is
controlled by $1/b+b/a+a^2/\sqrt U$ in the local
weighted estimates, uniformly in ring length.

## 2026-12-19 — An exact equal-speed criterion and a sharp degree bound

[Proved.] [One polynomial remainder](contrib/d4_crossings_20261219/COMMON_DEGREE.md)
tests all velocities of a simple full $2m$-direction
nearest-cell pencil. Equality requires trace degree
at least $\lfloor m/2\rfloor$ in squared cosine. The
bound is attained for abstract pencils.

## 2026-12-19 — Both 256-site qubit parities now have a mixed flux measurement

[Numerical.] The [odd run](contrib/qubit_energy_vertex_20261219/FLUX.md#odd-256-sites)
has 2.31% regression error. Both parity runs give fast
direct flux estimates in 0.3044–0.3066. The slower
estimate is unstable. One strip-to-ring comparison passes
all scalar directional tests and fails the matrix one.

## 2026-12-19 — A reverse swap through either wall sector forces a data interaction

[Proved.] The [four-state obstruction](contrib/d4_crossings_20261219/OPPOSITE.md#allowing-every-central-spin-state)
extends to all central wall states, including arbitrary
coherent combinations. The exterior coefficient is bounded
below by $M^\dagger M/105$ at the standard point.

## 2026-12-19 — Two-sided spacing on four states with the moving competitor included

[Proved, fixed-ring successive limits.] [Equal contacts](contrib/d4_long_marker_20261219/BOTH.md)
select $N$ free bits between guarded five-runs for every
$N\ge1$ on $(N+7)J$ sites, $J\ge2$. A one-marker layout
can move two sites in the same coefficient. Even its
full lowering is too small to win. Active transport in
the selected packet remains open.

## 2026-12-19 — Sharp comparison for block walks on qubit tapes

[Proved.] [Scalar open paths](contrib/d4_long_marker_20261219/PROPAGATION.md)
sharply bound the entire singular spectrum of carrier
passage and the marginal endpoint energy gain for
arbitrary noncommuting on-site matrices.

## 2026-12-19 — How far apart are the qubit ring and strip moments?

[Proved bounds, numerical application.] [Relative
correction intervals](contrib/qubit_energy_vertex_20261219/STRIP_RING.md)
use every probe direction and allow any number of currents.
At 1.783 the even 256-site and mode-one 22-site data
need about 30% and 14% in the two sign blocks to match.
The more discrepant block switches at strip length 128.

## 2026-12-19 — Exact current count from three matrix moments

[Proved.] The [positive-speed completion criterion](contrib/qubit_energy_vertex_20261219/COMPLETION.md)
tests any number of currents using the direct pair, energy
and inverse moments. A two-probe block needs exactly two,
three or four columns when feasible. The strip-to-ring
identification has additional infrared assumptions.

## 2026-12-19 — Full periodic qubit response on 22 sites

[Numerical.] [All 18 ground and mode channels](contrib/centred_stress_20261219/REAL.md#first-extension-to-22-sites)
pass the staggered partner check. At 1.783 the field-only
second-mode diagnostic stays near 1.53, while the third
moves to 2.40 and the mode-one second-to-third probe
eigenvalue ratio drops by a factor of ten.

## 2026-12-19 — A real basis and a signed partner rule on the interacting qubit ring

[Proved.] [Two antiunitary symmetries](contrib/centred_stress_20261219/REAL.md)
make all five rectangular Fourier sources real in
compatible momentum bases and pair the inverse Grams.
[Numerical.] The real solver reproduces the complex
measurements at both fields on even lengths 8–20.

## 2026-12-19 — Even qubit energy flux on 256 sites

[Numerical.] At all 27 geometries the
[local product errors](contrib/qubit_energy_vertex_20261219/LOCAL_FLUX.md#even-256-sites)
are 2.57%–5.58%, below every error in the 128-site
pilot. Direct flux gives conditional fast speeds
0.3057 and 0.3066 in two metrics. The weak direction
and reflection signs still fail exact reconstruction.

## 2026-12-19 — Carrier passage with a two-site marker displacement

[Proved, fixed-ring limits.] A [two-sided guard](contrib/d4_long_marker_20261219/COHERENT.md)
on four states gives a passage amplitude $87uv/2870$
through five carriers, moving the run by two sites.
The same contact connects both arrangements to a
seven-run with amplitudes $-16u/41$ and $16v/41$.

## 2026-12-19 — Selecting any tape length with two active reading species

[Proved, fixed-ring limits.] A [one-sided release](contrib/d4_long_marker_20261219/SPACING.md)
on physical $d=4$ selects $N$ free bits per $N+6$ sites
for every $N\ge1$, with both carrier species and both
stationary reads present. The second-order coefficient
has a price window of width $\Omega(N^{-2})$.

## 2026-12-19 — Both carriers can walk past all data without releasing a marker

[Proved, fixed-ring limits.] [Two carrier species](contrib/d4_long_marker_20261219/WALKS.md)
cross every ordinary bit on a four-state tape. The signed walk
and two stationary reads preserve every long marker and
the unrestricted ground comparison.

## 2026-12-19 — Long markers with compulsory guards and two isolated species

[Proved, fixed-ring limits.] A [four-state guarded bond](contrib/d4_long_marker_20261219/GUARDS.md)
selects arbitrary marker lengths $n\ge3$ with bit 1 required
on both sides, allowing both isolated carrier species.
The last edge can relax independently, changing the return
on $k$ carriers to $R_2+R_{k-1}$ for $k\ge2$.

## 2026-12-19 — A low-ratio period-five bond

[Computer-assisted proof.] A [period-five marker](contrib/d4_long_marker_20261219/SIMPLE.md)
uses only coefficient magnitudes 1 and 1.1 at physical
$d=3$ or $4$. Integer elimination on at most 64 dimensions
and a positive tail bound give a gap of at least 0.0066
on all compatible rings.

## 2026-12-19 — Arbitrary marker lengths with two carrier letters

[Proved.] A [two-carrier nearest-neighbour marker](contrib/d4_long_marker_20261219/README.md)
at physical $d=4$ selects every prescribed run length
$n\ge2$ at finite couplings, leaving arbitrary intervening bits.
The gap is uniform in volume. A price interval of width at
least $1/(256n)$ selects packed period $n+1$, also at $d=3$
with one data letter.

## 2026-12-19 — Four local probes test the qubit current hypothesis on rings

[Numerical.] In the [periodic four-probe test](contrib/centred_stress_20261219/CURRENTS.md)
the second mode-one inverse Gram eigenvalue at 20 sites
is 70.43 for $h=1.783$ and 1.41 for $h=1.772$ in the stated
basis. The third eigenvalue at 1.783 changes by a factor
above 28 from mode one to two.

## 2026-12-19 — Projecting currents before the two-mode charge test

[Proved under explicit scaling assumptions.] The
[current projection](contrib/centred_stress_20261219/QUOTIENT.md)
removes derivative improvements in a measured span.
A two-mode difference then cancels all remaining primary
weights, even for a product with different speeds.

## 2026-12-19 — Two fixed circle modes cancel the ground-sector correction

[Proved.] The [two-mode stress formula](contrib/centred_stress_20261219/FIXED_MODES.md)
recovers the linear free charge from two fixed circle modes,
with error $O(1/L)$ for each fixed quadratic symbol with a
zero. It covers every ground parity, including forced particles,
coherent zero modes and changing offsets.

## 2026-12-19 — Full stress response on the interacting qubit rings

[Numerical.] [Full inverse moments](contrib/centred_stress_20261219/RING.md)
for both qubit fields through $L=20$ show large sensitivity
to placement of the energy density. At $h=1.783$, $L=20$,
mode two, the site response 77.21 becomes 1.247 after projecting
out the field. The field ordering reverses at mode three.

## 2026-12-19 — A second four-state charge-six point removes the group field

[Computer-assisted proof, finite member.] The
[field-free period-16 chain](contrib/d4_crossings_20261219/ONE_TWELVE.md)
at physical $d=4$ has leading free $c_L=c_R=6$. Two interval
calculations agree on the signed link and both exterior vectors.
Dropping two on-site projectors costs a correlated axis and source
change. The slowest emergent speed is about $8.78\cdot10^{-73}$.

## 2026-12-19 — A qubit stress cutoff with full weight on transmitted modes

[Proved, quadratic chains.] A [grid minimum
estimate](contrib/centred_stress_20261219/PLATEAU.md)
gives one positive measurement with a uniform
finite-size bound and the linear count for
$1\ll L|q|\ll L$ on qubits. It keeps the full XX
signal at length 256 and mode eight and removes
the forced Ising transition at length 257.

## 2026-12-19 — Finite checks of the stress filters include a flat qubit band

[Numerical.] [Ground-space tests](contrib/centred_stress_20261219/FILTER.md#qubit-checks-and-scale-costs)
include critical, frustrated and flat-band qubit
rings. Explicit XX and defect formulas illustrate
the slow approach of the filtered response to the
charge normalization.

## 2026-12-19 — A parity-safe positive stress filter for free chains

[Proved.] A [modified inverse moment](contrib/centred_stress_20261219/FILTER.md)
gives the linear-mode count on arbitrary ground
sectors of a fixed quadratic Majorana chain when
$1\ll L|q|\ll L$. A second choice gives a uniform
dimension-only bound at finite size and the same
count for $L|q|^3\to\infty$ and $q\to0$.

## 2026-12-19 — A fixed Ising bond defeats a simultaneous finite-ring stress bound

[Proved.] [Odd antiferromagnetic qubit rings](contrib/centred_stress_20261219/KINK.md)
force one mobile defect. At $g=1/2$ its response
is asymptotic to $1/(Lq^4)$, divergent even for
$1\ll m\ll L^{3/4}$. Every raw bond gauge has
the divergent lower bound. The contribution vanishes
when the infinite-size limit is taken first.

## 2026-12-19 — A finite-ring stress obstruction on qubits survives every bond gauge

[Proved counterexample.] On a [twisted qubit
ring](contrib/centred_stress_20261219/TWIST.md)
both the site response and the least raw inverse
moment over all one-site gradients diverge at a
particle transfer. This includes varying chains with
$1\ll Lq\ll L$. The fixed-model infrared bound
remains open.

## 2026-12-19 — A positive stress response invariant under bond redistributions

[Proved.] A [site-centred inverse moment](contrib/centred_stress_20261219/README.md)
depends only on the Hamiltonian and the chosen state.
For nearest-neighbour quadratic Majorana chains with
filled-sea ground states it has a dimension-only
finite-size bound and recovers $c/(24\pi)$ after
division by $|q|$ at regular crossings. The general
interacting bound remains open.

## 2026-12-19 — Charge four without a group field at physical dimension four

[Computer-assisted proof, finite member.]
[A 19-pair chain](contrib/d4_crossings_20261219/FIXED_EIGHT.md)
at period twelve has leading free charge four,
no group field and $h_{01}=h_{11}$. It requires
a source phase with slope about $5.35\,10^{-12}$.
The uniform physical entropy window has coefficient $4/3$.

## 2026-12-19 — A common pair calibration across both 256-qubit parity sectors

[Numerical.] [Sharing the two span ratios](contrib/qubit_pair_vertex_20261219/SPANS.md#one-calibration-across-both-parity-sectors)
fitted to pairs predicts 3,840 mixed-span four-point
entries within 0.889%. With a single shared alignment
the 1,536 neutral product tests still need a ratio
of 1.070825.

## 2026-12-19 — Testing two qubit currents at one geometry

[Proved conditional criterion, numerical pilot.]
[Two flux normalizations](contrib/qubit_energy_vertex_20261219/LOCAL_FLUX.md)
recover both speeds independently under the exact
model. Larger estimates stay within 0.331–0.341
at 128 sites across all 27 placements. The slower
estimates and product identity are inconsistent.

## 2026-12-19 — First mixed energy-current measurement on 128 qubits

[Numerical.] The [physical flux pilot](contrib/qubit_energy_vertex_20261219/FLUX.md#even-128-site-pilot)
has 2.85% off-diagonal norm in the energy bases
for its direct tensor and 20.65% for the image.
The speed estimates disagree at this size.

## 2026-12-19 — Physical comparisons with the tunable rank-one link

[Proved.] The three [four-state rank-one variants](contrib/d4_crossings_20261219/AXIS_LIMITS.md)
retain fixed-coupling wall order. Their errors per cell
in units of $\lambda^2$ are bounded by a constant times
$h+1/(U\lambda^2)$ with $h=\lambda,\sqrt\lambda$
or $\lambda^{1/5}$. Simple reference crossings then
give simultaneous thermal and entropy windows.

## 2026-12-19 — A weak source phase adds a link at fixed high axes

[Proved, fixed-ring leading coefficient.] [The positive
channel](contrib/d4_crossings_20261219/FIXED_AXES.md)
admits a real rank-one correction with only the source
phase varying besides the scales. This includes the
19-pair four-state bond at $r=0$.

## 2026-12-19 — One varying axis for the signed four-state link

[Proved, fixed-ring weak limit.] [One changing
rotation](contrib/d4_crossings_20261219/ONE_AXIS.md)
and a source drift of order $\sqrt\lambda$ give
the arbitrary rank-one correction with error
$O_L(\lambda^{5/2})$ up to a scalar. The new
spectator return is included.

## 2026-12-19 — Cross-predicting 1,920 qubit pair moments on the even 256-site chain

[Numerical.] [Two pair amplitudes](contrib/qubit_pair_vertex_20261219/SPANS.md#256-sites-even-sector)
fitted on two-point data predict all mixed-span
four-point entries within 0.609% across 16 geometries.
The mixed neutral product test still needs a ratio
of 1.04571 at best under the stated alignment.

## 2026-12-19 — An independent rank-one link in the four-state transfer

[Proved, fixed-ring leading coefficient.] A
[rotation of both group tests](contrib/d4_crossings_20261219/TILT.md)
and a small source change add $\tau u_nu_0^t$
for arbitrary real $\tau$. The extra parameter uses
the existing matrix-unit support and requires correlated
tuning with the weak scale.

## 2026-12-19 — Testing qubit mode assignments against a mixed flux tensor

[Conditional result and synthetic validation.] The [flux fitter](contrib/qubit_energy_vertex_20261219/FLUX.md#reproduction-and-an-arbitrary-rank-bound)
checks both signs in the fitted energy bases. Even with more
than two Gaussian currents the larger inferred speed cannot
exceed the maximum sector speed under the exact hypothesis.

## 2026-12-19 — A mixed energy-flux test of the proposed qubit modes

[Conditional identities and measurement plan.] A
[physical energy-current insertion](contrib/qubit_energy_vertex_20261219/FLUX.md)
links opposite antiunitary signs. Two normalizations predict
singular values equal to squared and ordinary speeds, respectively.
The full dense contraction test passes in both small-chain parities.

## 2026-12-19 — An unavoidable two-bit return in the reverse four-state source

[Proved.] A [reverse virtual swap](contrib/d4_crossings_20261219/OPPOSITE.md)
on the head has a nonzero interior Pauli coefficient for every
nonzero source. Independent endpoint prices alone cannot be added
this way with bounded nearest-neighbour counterterms.

## 2026-12-19 — Physical interval entropy through a quadratic touching

[Proved, simultaneous limits.] In the [four-state crossover](contrib/d4_crossings_20261219/MERGER_ENTROPY.md)
the leading interval entropy is
$\tfrac13\log\ell+\tfrac13\log(1+\ell\sqrt{(w_*-w)_+})$
on $8\ell$ physical sites. The law allows the squared source
ratio $w$ to vary with the sample.

## 2026-12-19 — Uniform entropy comparison for shrinking occupied intervals

[Proved.] A [short Fermi interval of width $h$](contrib/d4_crossings_20261219/ARCS.md)
contributes the scalar half-circle entropy at length
$\operatorname{round}(\ell h/\pi)$ up to a bounded error.
The result allows smooth multiband rotations and arbitrarily
small widths.

## 2026-12-19 — Thermal crossover at a four-state quadratic touching

[Proved, simultaneous limits.] At the [two-label transition](contrib/d4_crossings_20261219/MERGER.md)
the scaled physical free energy drop has both a $u^{3/2}$
term and a $u^2$ term for $u=T/\lambda^2$. The first coefficient
is a crossover integral in the squared-amplitude detuning divided
by $u$.

## 2026-12-19 — Sharp input tolerances for four-state leading charges five and six

[Computer-assisted proof.] [Worst-case relative boxes](contrib/d4_crossings_20261219/SIGNED_RADII.md)
are bracketed near $4.104753\,10^{-35}$ and $2.066351\,10^{-55}$.
Explicit nearby inputs lose one unit of leading charge while preserving
the spacing.

## 2026-12-19 — Physical entropy coefficients five thirds and two on four states

[Proved, simultaneous limits.] [Ten and twelve bits](contrib/d4_crossings_20261219/TWO_LIMITS.md)
give logarithmic entropy coefficients $5/3$ and $2$ on
$14\ell$ and $16\ell$ physical sites when
$1\ll\ell\ll\lambda^{-1/2}$ with early spectator splitting and
$U\ge\lambda^{-3}$. Thermal and finite-size matching use the
actual unequal velocities.

## 2026-12-19 — Full physical comparison for the two-label four-state chains

[Proved.] The [second-order bound](contrib/d4_crossings_20261219/TWO_BLOCKS.md)
includes all physical sectors. The early signed model has
error $O(\lambda^3+1/U)$ per site with $n/2$ active spins
per selected cell. Its residual parity sign is $(-1)^{n/2}$.

## 2026-12-19 — Four-state wall periods fourteen and sixteen at fixed couplings

[Proved.] [Order for both two-label walls](contrib/d4_crossings_20261219/WALLS.md)
includes the leading charge five and six examples. The incompatible-ring
cost stays positive and low momenta repeat with exponentially small errors.
The infrared dynamics inside the ordered cells remain open.

## 2026-12-19 — Weaker high-penalty requirement in the four-state chain

[Proved.] [One swap and one walk move](contrib/d4_crossings_20261219/SCALES.md)
necessarily change a wall test. Paying this term locally gives
error $O(\lambda^3+U^{-1})$ per site and the same thermal and
entropy windows already at $U\ge\lambda^{-3}$.

## 2026-12-19 — Physical pattern control with small on-cell gaps

[Proved, conditional criterion.] [Internal decoration prices](contrib/small_marker_order_20261219/DECORATIONS.md)
may tend to zero without a loss in the wall order or surface bounds.
The cut only tests the shape of a cell and preserves its internal price
in expectation.

## 2026-12-19 — Four states and leading free charge six

[Computer-assisted proof, finite member.] A [twelve-bit
nearest-neighbour model](contrib/d4_crossings_20261219/TWELVE.md) selects
period 16 and has twelve simple Majorana slopes per direction
in the leading free band. The very fine tuning, smallest speed
near $2.62\,10^{-72}$ and fixed-ring order of limits matter.
The microscopic conformal limit remains open.

## 2026-12-19 — A single weak scale after high projection for the signed four-state chain

[Proved, fixed rings.] The [spectator term](contrib/d4_crossings_20261219/EARLY.md)
can enter at order $\lambda$, alongside the wall interaction.
Mixed returns and the two-spectator return are scalar after
compression. This gives the same leading charge five in the
ten-bit example with a simpler scale choice.

## 2026-12-19 — At 128 sites one pair amplitude per quadrature predicts mixed four-point data

[Numerical.] On the [even four-term qubit state](contrib/qubit_pair_vertex_20261219/SPANS.md#128-sites-even-sector),
two-point span ratios predict all 120 nonreference
four-point entries from eight references with maximum
discrepancy below 1.012%. The Gaussian product test
still has an 11.51% worst discrepancy on the mixed spans.

## 2026-12-19 — Four physical states reach leading free charge five

[Computer-assisted proof, finite member.] The [ten-bit signed wall](contrib/d4_crossings_20261219/TEN.md)
selects period fourteen without a group field. Both
transfer calculations certify ten simple crossings
of each slope sign, hence $c_L=c_R=5$ in the leading
free band. The slowest normalized velocity is about
$1.64\,10^{-49}$. The microscopic CFT remains open.

## 2026-12-19 — An arbitrary negative wall channel on four physical states

[Proved, fixed-ring leading order.] The [signed wall construction](contrib/d4_crossings_20261219/SIGNED.md)
gives every time weight $1-\eta e^{-g s}$ with
$\eta\ge0,\ g>0$. Projecting the unused Majoranas
one order earlier removes an otherwise unwanted
interaction on the bits. Crossing growth remains open.

## 2026-12-19 — A simultaneous matching test for the two qubit pair separations

[Proved, criterion.] The [two-span test](contrib/qubit_pair_vertex_20261219/SPANS.md)
asks whether one real ratio per quadrature matches
all mixed-span moments. Its minimax threshold reduces
to exact comparisons of at most three rational powers
per dual candidate.

## 2026-12-19 — A calibration-free four-pair test and the role of the boundary means

[Numerical and conditional.] For the [qubit pair quadratures](contrib/qubit_pair_vertex_20261219/ROTATIONS.md),
global rotations of the even moments require a 6.67%
correction at 128 and 2.33% even or 1.83% odd at
the matched 256 placement. Including all shifted
placements at 256 raises these to 8.01% and 4.41%.

## 2026-12-19 — Four-window qubit vertex tests at 256 in both parities

[Numerical.] Both [IAS pair and current runs](contrib/qubit_pair_vertex_20261219/README.md#both-256-site-parities)
passed the checkpoint and contraction checks. Worst
neutral product discrepancies drop from 10.82% even
at 128 to 4.45% even and 4.04% odd at 256. A shared
256 calibration costs 6.23%. Current tests depend
strongly on placement.

## 2026-12-19 — Independent endpoint turns and a necessary two-turn correction

[Proved.] On the [rotated four-letter reader](contrib/d4_rotated_reader_20261219/ENDS.md)
one row controls both turn strengths without losing
guard selection. Two simultaneous turns can produce
an additional bivector already on one bit.

## 2026-12-19 — Four physical states with pinned guards and full-rank read hops

[Proved, fixed-ring limits.] A [rotated reader](contrib/d4_rotated_reader_20261219/README.md)
selects disjoint guarded dimers with a uniform final
gap of at least $8/9$. Both carrier states still move
on all data edges with nonzero singular values. All
spacings remain degenerate on this bond.

## 2026-12-19 — Arbitrary tapes from a four-state virtual carrier

[Proved, fixed rings.] A [four-state bond](contrib/d4_spin_dimer_20261219/SPACING.md)
selects every prescribed period $n+6$ with $n$ free
bits, in successive limits. A virtual two-state carrier
runs the length of the tape and gives a spacing margin
of order $n^{-3}$. Data dynamics remains open.

## 2026-12-19 — A uniform grammar gap with both guards and free carriers

[Proved.] A [four-state three-transition
bond](contrib/d4_spin_dimer_20261219/WORDS.md)
fixes both guard bits of every dimer while allowing
single carriers. Its first return has gap at least
$1/15$. A subsequent alternating walk preserves all
dimer locations.

## 2026-12-19 — Disjoint four-state tiles from three reversible transitions

[Proved, unrestricted fixed rings.] A [nearest-neighbour
four-letter bond](contrib/d4_spin_dimer_20261219/TILES.md)
selects free bits and disjoint $0AB0$ tiles. The absence
of a release at a shared guard generates its exact price.
Distances between tiles are still free.

## 2026-12-19 — A guard-selection obstruction in the two-source four-state layer

[Proved.] For the [matched nonorthogonal
dimer](contrib/d4_spin_dimer_20261219/CONFLICT.md)
with either source acting only on the wrong bit,
excluding both one-sided wrong guards at the first
return allows a nonzero release of the correct dimer.

## 2026-12-19 — How far the mixed qubit arrays are from a product of two pairs

[Numerical.] Including all four probes, the [free-pair
fit](contrib/qubit_four_current_20261219/FACTOR.md) still
requires some four-point correction above 2.44% even
and 2.27% odd at 256. All six minima decrease between
the two even sizes.

## 2026-12-19 — Four-current qubit measurements at 256 in both parity sectors

[Numerical.] At physical $d=2$ the [256-site
four-current tests](contrib/qubit_four_current_20261219/README.md#both-parities-at-256)
give repeated-probe Wick discrepancies below 1.1% of the
absolute pairing sum. Weak mixed orderings reach 10.55%
even and 9.84% odd. The alternating deviations grow from
even 128 to 256.

## 2026-12-19 — Stationary four-letter guards with unequal hops

[Proved.] A [nearest-neighbour high
layer](contrib/d4_spin_dimer_20261219/UNEQUAL.md) forces
a $+X$ bit between any two carriers one bit apart. A
matched product dimer then has stationary guards with
arbitrary unequal strengths of the interior read.

## 2026-12-19 — Stationary four-state dimers lose bulk read directions at equal hops

[Proved.] A [guarded spin dimer](contrib/d4_spin_dimer_20261219/GUARD.md)
has two simultaneous endpoint turns. At equal strengths
all same-end return matrices on tape bits lie in the
algebra of tape parity and a single terminal Majorana.

## 2026-12-19 — A four-state spin dimer and a conditional head exchange

[Proved, fixed-ring reduction.] A [four-letter nearest-neighbour
penalty](contrib/d4_spin_dimer_20261219/README.md) retains a
two-state dimer, exchanges a dimer and an isolated head
across a bit, and gives a separate $2/11$ price between
dimers. Spacing and correlated emission are open.

## 2026-12-19 — A quadratic band touching driven by the second wall state

[Computer-assisted proof.] At fixed four-bit spacing a
[second allowed wall channel](contrib/d4_crossings_20261219/SECOND.md)
changes the leading charge from two to one. The unique
transition for $0\le r\le1/10$ is at $r\simeq0.081700822$,
with quadratic zeros at $\pm\pi/2$.

## 2026-12-19 — An exact common speed for the leading four-bit band

[Computer-assisted proof.] A [single continuous walk
control](contrib/d4_crossings_20261219/EQUAL.md) with the other
hops $-15,6,-20$ gives leading $c_L=c_R=2$ on four states
with equal speed at all eight zeros. The common speed
is extremely small.

## 2026-12-19 — The speed cost of the four-state crossing points

[Computer-assisted proof.] The [velocity
intervals](contrib/d4_crossings_20261219/MATCHING.md#certified-velocities)
give speed ratios 1.51345, 3.81608 and 5.20895 at four,
six and eight bits. At eight bits the smallest speed times
the largest walk amplitude is only $3.41\,10^{-34}$.

## 2026-12-19 — A physical entropy coefficient of four thirds on four-state sites

[Proved, moving window.] In the eight-bit nearest-neighbour
model the [interval entropy](contrib/d4_crossings_20261219/ENTROPY.md)
on $12\ell$ physical sites is $(4/3+o(1))\log\ell$ for
$1\ll\ell\ll\lambda^{-1/2}$ with $U\ge\lambda^{-5}$
in translation-invariant compatible ground-state limits.

## 2026-12-19 — Thermal and spectral matching for the nearest-neighbour four-state models

[Proved, moving windows.] At $U\ge\lambda^{-5}$ the
[physical comparison](contrib/d4_crossings_20261219/MATCHING.md)
gives the $2n$-slope free-energy coefficient when
$\sqrt\lambda\ll T/\lambda^2\ll1$ and the centred finite
spin trace for $J^2\lambda\to0$, including the charge-four
member.

## 2026-12-19 — Physical order and momentum copies for the four-state crossings

[Proved.] The [four-state order proof](contrib/d4_crossings_20261219/ORDER.md)
gives long-range YX order and exponentially accurate physical
momentum copies at sufficiently separated **fixed** couplings.
The eight-bit example has period twelve. Its fixed-coupling
central charge remains open.

## 2026-12-19 — The four-state band on the unrestricted physical space

[Proved, finite members.] A [local two-cell
rotation](contrib/d4_crossings_20261219/BLOCKS.md) retains the
quadratic spin Hamiltonian on good cells with positive
uncovered-site prices. At $U\ge\lambda^{-5}$ the uniform
energy comparison costs $O(\lambda^3)$ per site against
an order-$\lambda^2$ band.

## 2026-12-19 — Local spacing costs without an imposed tape cutoff

[Proved.] The [four-state cell decomposition](contrib/d4_crossings_20261219/CELLS.md)
controls all gap lengths by fixed-range terms. The order-one
walk and a fraction of the high prices pay a positive constant
per site outside selected cells, with arbitrary payload bits.

## 2026-12-19 — A local high inverse on the four-state bond

[Proved, fixed couplings.] A finite-depth [local
reduction](contrib/d4_crossings_20261219/LOCAL.md) recovers
the same simultaneous contact on clean neighbourhoods of
the nearest-neighbour four-state chain. Defects still cost
order $U$, with comparison error $O(\sqrt{\lambda/U}+1/U)$
per site uniform in length.

## 2026-12-19 — Quantified tuning of the four-state leading bands

**[Computer-assisted proof.]** [Worst-case relative boxes](contrib/d4_crossings_20261219/RADII.md) around the specified four-, six- and eight-bit points preserve their leading charges through $9\,10^{-6},2\,10^{-12},2\,10^{-21}$ respectively. Explicit changes of $1.03\,10^{-5},2.1\,10^{-12},2.12\,10^{-21}$ reduce the counts without changing spacing. This is point-specific and keeps the high tests fixed.

## 2026-12-19 — Leading charge four at four physical states with nearest-neighbor bonds

**[Computer-assisted proof, finite member.]** The [eight-bit asymmetric walk](contrib/d4_crossings_20261219/README.md#eight-bits-and-leading-charge-four) gives **leading free $c_L=c_R=4>3=d-1$**. A small group field and finely specified walk ratios enter the certificate. All tape lengths compete. The fixed-ring limits remain essential. Neither an arbitrary-charge family at $d=4$ nor a fixed-coupling microscopic CFT is established.

## 2026-12-19 — Four-state nearest-neighbor payload certificates at leading charges two and three

**[Computer-assisted proof.]** [Two finite members](contrib/d4_crossings_20261219/README.md) select four and six bits per tape on four physical states. Exact spacing checks and interval determinant signs give four and six real slopes of each sign respectively. The six-bit walk uses tightly specified ratios. A microscopic CFT and unbounded count remain open.

## 2026-12-19 — Asymmetric four-state payload walk with certified leading charge one

**[Computer-assisted proof, one finite member.]** An [integer walk](contrib/d4_domain_reader_20261219/ASYMMETRIC.md) with eight reversible moves gives leading free $c_L=c_R=1$ at $n=2$ on four-state nearest-neighbor sites. A rational certificate checks every competing length and strict band inequalities, giving an open walk region.

## 2026-12-19 — An unrestricted four-state reduction with full-rank quadratic payload transfer

**[Proved, fixed-ring leading band.]** The [new wall](contrib/d4_domain_reader_20261219/PAYLOAD.md) selects every even tape length $n$ in explicit windows and couples the payloads by an invertible $n$ by $n$ Majorana matrix $OG$ with $O$ an orthogonal involution and $G>0$. Only $\dim\ker[O,G]$ counts soft branches of each sign. Establishing a growing count remains open.

## 2026-12-19 — A four-state wall that couples both mobile heads

**[Proved, fixed-ring high limit.]** A [nearest-neighbor virtual wall swap](contrib/d4_domain_reader_20261219/JUNCTION.md) couples the two neighboring terminal species on four physical letters. The joint coefficient matrix has positive determinant. A tuned source cancels the return on ordinary bits even when neither head touches.

## 2026-12-19 — Calibrating the 128-site staggered pair against neutral products

**[Numerical, exact finite optimization.]** On the [128-site even data](contrib/qubit_pair_vertex_20261219/README.md#even-128), the best simultaneous neutral product ratio is 1.108229 over all positive quadrature calibrations. The chirality current cycles have 0.86–1.21% residuals at the witness. The hopping current gives much weaker signals.

## 2026-12-19 — Separated four-current measurements on the 128-site qubit

**[Numerical.]** On the 128-site even state the [16 geometries](contrib/qubit_four_current_20261219/README.md#even-128) give four-point discrepancies below 1.14% for density and 0.77% for hopping in units of the absolute Wick sum. One mixed order reaches 12.18% on a much smaller signal. The normalized third moments are visible for both even probes.

## 2026-12-19 — Testing a single Gaussian phase in the staggered qubit pairs

**[Proved conditional, measurement plan.]** The [separated-window identities](contrib/qubit_pair_vertex_20261219/README.md) eliminate an arbitrary common random phase and unknown Gaussian covariance. Three neutral products, a current difference and a two-current insertion must admit one quadrature calibration. The new filter targets the observed neighboring carrier. Direct 16-site tests check 4,050 entries.

## 2026-12-19 — A four-current Gaussianity check on the qubit candidate

**[Conditional criterion and measurement plan.]** A
[separated four-window test](contrib/qubit_four_current_20261219/README.md)
checks the Gaussian assumption behind the two-speed
measurement without using energy densities. Dense
small-chain and synthetic checks pass. Codex GPT-6,
no independent review.

## 2026-12-19 — A larger spacing window with the finite-read marker price

**[Proved, leading spacing. Computer-assisted, listed ranks.]**
Using [the actual scalar gain](contrib/d5_recorded_20261219/PRICING.md)
in the five-state marker price gives spacing for
$t\le2^{-2n-9}$. A separate exact check gives the
charge-ten example at $t=2^{-98}$. Codex GPT-6,
no independent review.

## 2026-12-19 — Exact five-state transfer certificates up to charge ten

**[Computer-assisted, leading band.]** The [rational heat
calculation](contrib/d5_recorded_20261219/TRANSFER.md)
certifies every even $2\le n\le20$ at $t=2^{-8n-12}$
with the original price. This includes $c_L=c_R=10$
in the leading free theory. Codex GPT-6, no independent review.

## 2026-12-19 — An explicit all-length read window on five physical states

**[Proved for the leading operator.]** For every even $n$
the [five-state cutoff](contrib/d5_recorded_20261219/CUTOFF.md)
$0<t\le2^{-11n-20}$ guarantees unrestricted leading
selection on sufficiently large compatible rings and
a definite transfer of rank $n$. The proof also gives
a size bound and a lower bound on the symmetric part.
The coupling hierarchy remains severe. Codex GPT-6,
no independent review.

## 2026-12-19 — A quantitative bound on adding a third domain-reader state

**[Proved, direct interior steps.]** A [four-state boundary](contrib/d4_domain_reader_20261219/NEUTRAL.md)
with a third neutral state misses the independent reading
table by at least half the combined hop magnitude in
Frobenius norm. This covers arbitrary complex encodings
and neutral hopping. Codex GPT-6, no independent review.

## 2026-12-19 — Gapping the spectator Majoranas with one physical Pauli product

**[Proved, first-order splitting.]** A [same-group bond](contrib/d4_domain_reader_20261219/SPECTATOR.md)
removes the spectator multiplicity on even four-state
tapes. Its gap is at least $2w/[n(|m|+w)]$ in the
leading coefficient. Exactly $2^{n/2}$ states remain
per tape. Codex GPT-6, no independent review.

## 2026-12-19 — Exact Majorana algebra of the four-state endpoint response

**[Proved, fixed paths.]** The [relative terminal rotations](contrib/d4_domain_reader_20261219/SWEEP.md)
generate every pair of tape Majoranas for equal reads
with nonzero species mass and at generic parameters.
The remaining common identity factor has exact dimension
$2^{\lceil n/2\rceil}$. Codex GPT-6, no independent review.

## 2026-12-19 — When both endpoint costs leave all tape bits untouched

**[Proved, domain paths.]** For two or more bits and
positive hops, a [simultaneous spectator factor](contrib/d4_domain_reader_20261219/ENDPOINTS.md)
of full data dimension exists exactly at equal hops
with no interior species splitting. Arbitrary endpoint
masses are allowed. Codex GPT-6, no independent review.

## 2026-12-19 — Exchange between four-state walls through an arbitrary tape length

**[Proved, leading band.]** Unequal wall charges give a
[ferromagnetic exchange](contrib/d4_domain_reader_20261219/ISING.md)
through every selected length. With ordinary hopping
the coupling falls as $n^{-4}$. Tuning a transverse field
gives one leading Ising mode of chiral charge $1/2$.
The mode count remains fixed. Codex GPT-6, no independent review.

## 2026-12-19 — Spinful four-state walls and a data-independent contact turn

**[Proved, fixed-ring reduction.]** The [two-state wall variant](contrib/d4_domain_reader_20261219/CONTACT.md)
retains a spin at either orientation of a group change.
A virtual swap charges any chosen reader projector at
one or two contacts with exact prices $5/44,9/52$ in
the contact unit. Codex GPT-6, no independent review.

## 2026-12-19 — One-site Bell wall motion cancels at second order

**[Proved, domain-reader paths.]** A [one-bit transfer](contrib/d4_domain_reader_20261219/SHIFT.md)
between selected four-state intervals returns with no
intercell term at second order. A unitary transfer gives
only a scalar. Codex GPT-6, no independent review.

## 2026-12-19 — Exact full-read degeneracy and polynomial spacing at four states

**[Proved, compressed paths.]** The [domain reader spectrum](contrib/d4_domain_reader_20261219/SPECTRUM.md)
has a characteristic polynomial of degree $2(n+1)$
raised to the power $2^n$. Both reads can be active
while selecting any length with a polynomial price
window and retaining $2^n$ ground states per tape.
Intercell dynamics are open. Codex GPT-6, no independent review.

## 2026-12-19 — A four-state entangled wall with one two-state reader per tape

**[Proved, fixed-ring reduction.]** A [nine-transition
bond](contrib/d4_domain_reader_20261219/README.md) pins the
YX boundaries in a Bell state and leaves exactly one XY
reader in each interval. Its walks implement all signed
and bit-changing edge reads. With the read switched off,
a polynomial price window selects any data length.
Intercell transfer remains open. Codex GPT-6, no independent review.

## 2026-12-19 — A subinterval test for proposed carrier markers

**[Proved for the stated high layer.]** With only carrier
bonds active, nonnegative isolated pair energies force the
[finite return](contrib/d4_guarded_dimer_20261219/RUNS.md)
on every zero-cost run to vanish on every cut. A four-state
example with shifted erasures has exactly $m+1$ open-run
zero states on $m$ carriers. Codex GPT-6, no independent review.

## 2026-12-19 — Simultaneous X and Y turns at four states

**[Proved, fixed-ring paths.]** The [four-state wall](contrib/d4_guarded_dimer_20261219/TURNS.md)
can turn a free head with independent X and Y strengths
at opposite endpoints. The repeated contact A0B contributes
to both diagonals. This gives both turns on each path,
while the earlier recorded theorem uses only the far one.
Codex GPT-6, no independent review.

## 2026-12-19 — Guarded dimer walls with four physical letters

**[Proved, invariant subspaces.]** A [four-state bond](contrib/d4_guarded_dimer_20261219/README.md)
uses two mobile species as its own wall. The low compression
keeps all bit-changing walks inside a tape and kills both
wall releases. Selecting these subspaces and emitting
correlated pairs remain open. Codex GPT-6, no independent review.

## 2026-12-19 — Thermodynamic and interval matching on five physical states

[Proved in joint limits.] The [five-state full-space
comparison](contrib/d5_recorded_20261219/MATCHING.md) transfers the free
response, ordered finite-size levels, centred trace and
physical interval entropy with log coefficient $n/6$. The
length limit can precede the temperature and entropy windows.

## 2026-12-19 — An exact finite contradiction for the mixed qubit strip fit

[Computer-assisted, conditional.] The common-speed two-primary
fit of $n,D_1$ fails on the two even states even with 5%
matched two-point corrections and 20% errors in the Ward
signals. [Proof with rational witnesses](contrib/qubit_energy_vertex_20261219/DILATION.md)

## 2026-12-19 — Testing qubit probe mixtures at two sizes

[Numerical, conditional.] Allowing [two primary mixtures
per sign](contrib/qubit_energy_vertex_20261219/MIX.md) weakens the one-speed
obstruction. Crossed spatial filters supply a further trace
test. At 5% two-point error and 6% Ward error the positive
block has no common fit to the two even sizes.

## 2026-12-19 — Mixed qubit vertices constrain one-speed fits even at free dimensions

[Numerical, conditional.] Including $n,D_1$ and $K_1,D_2$
mixed pairs raises the minimum errors to 23.94% and 21.92%
on the 256-site states, even at arbitrary nonnegative
per-probe dimensions. [Test and certificates](contrib/qubit_energy_vertex_20261219/CROSS.md)

## 2026-12-19 — Fixed-coupling order on five physical nearest-neighbour states

[Proved.] The [original five-letter family](contrib/d5_recorded_20261219/ORDER.md)
retains its period on long compatible rings at sufficiently
separated fixed couplings. The W positions fluctuate. A
physical Bragg peak survives, and low spectra match at
momenta shifted by $2\pi/(n+6)$ up to exponentially small
errors. The interacting CFT is still open.

## 2026-12-19 — The 256-site odd endpoint fit agrees on the dimension tradeoff

[Numerical.] Both 256-site qubit parities need over 39%
error for the common-speed test at unit dimension and
under 10% for independent dimensions in $[0,2]$.
[Comparison](contrib/qubit_energy_vertex_20261219/COMMON.md)

## 2026-12-19 — A bounded-range wall rotation on five physical letters

[Proved.] The [local wall calculation](contrib/d5_recorded_20261219/WALL.md)
recovers the wrong-bit penalty, the complete paired source
and the scalar order-$M^{-2}$ correction at finite asymmetry.

## 2026-12-19 — Uniform local elimination for the first two five-state penalties

[Proved.] The [upper circuits](contrib/d5_recorded_20261219/LOCAL.md)
of the original five-state schedule implement both high
returns uniformly in length. They charge the remaining
large transitions to nearby forbidden pairs.

## 2026-12-19 — A local phase measurement that tolerates large positive terms

[Proved, conditional criterion.] A [window measurement](contrib/d5_recorded_20261219/DETECTOR.md)
extends the local order estimates to positive interactions
of unrestricted strength that commute with the measurement.
In the five-state bond it detects a full correctly guarded
cell and its successor.

## 2026-12-19 — A shorter simultaneous schedule for the five-state bond

[Proved, fixed ring.] A [joint elimination](contrib/d5_recorded_20261219/POWERS.md)
reduces the largest sufficient exponent from 92 to 10 at
the same $M^{-2}$ data scale. This uses the exact columns
on neutral words.

## 2026-12-19 — A signed five-letter variant and one simultaneous schedule

[Proved, fixed ring.] [Alternating virtual paths](contrib/d5_recorded_20261219/ALTERNATING.md)
let one remove $WW\leftrightarrow BB$ from the five-letter
model. A two-control simultaneous schedule suffices, still
with an extreme hierarchy.

## 2026-12-19 — Qubit endpoint test at 256 sites in even parity

[Numerical.] The [common-speed Ward test](contrib/qubit_energy_vertex_20261219/COMMON.md)
needs 40.3% corrections at dimension one. At 10% error a
dimension cap of 1.85 suffices. The two conclusions move
in different directions with length.

## 2026-12-19 — Five physical states give unbounded leading free charge

[Proved, leading band.] The [five-state nearest-neighbour
family](contrib/d5_recorded_20261219/README.md) selects period $n+6$
at the data order and gives $c_L=c_R=n/2$ for every even
$n\ge2$. The high eliminations are at fixed ring size.
Fixed-coupling marker order and the microscopic CFT remain
open for this family.

## 2026-12-19 — The five-letter bond emits two separately recorded heads

[Proved, fixed ring.] The [source and its full return](contrib/d5_recorded_20261219/SOURCE.md)
select $1AWWB0$ and give the two edge paths. Their record
weights have exact uniform marginals and nonzero correlation.
The release cost also penalizes empty tapes at the data scale.

## 2026-12-19 — Five letters supply the two turns and the near contact

[Proved, fixed-ring limits.] A [nearest-neighbour bond](contrib/d5_recorded_20261219/README.md)
generates the two far turns, a common limiting left record cost
and half-release costs $4,4/t^2$ on the double wall. The high
penalty allows shared bits between bare walls. This is a new
parameter schedule.

## 2026-12-19 — Reading during a hop preserves the quadratic return

[Proved, effective interaction.] Swapping the strengths of ordinary and bit-flipping hops conjugates the transfer by alternating signs up to a global sign. Both limits give the growing leading free count under the stated common endpoint assumption. [Proof and tests](contrib/edge_readout_20261219/README.md).

## 2026-12-19 — A correlated denominator for five-state wall release

[Proved.] Three additional reversible bond entries make the two half releases cost exactly $p$ and $2p$ while the whole released wall has zero penalty. Both guards may store bits separately. [Uniform penalty gap and conditional source calculation](contrib/d5_double_wall_20261219/RECORD.md).

## 2026-12-19 — Even-parity replication of the 256-site qubit vertex

[Numerical.] Both parities give smaller estimates near .05 on the full grid. With the two fixed probes, all 54 ratios at 256 sites exceed the largest of the 27 pilot values under the mixture test. Reflection discrepancies persist. [Comparison](contrib/qubit_energy_vertex_20261219/L256.md).

## 2026-12-19 — A five-state double wall with paired guard release

[Proved, fixed-ring reduction.] A virtual mixing of AA and BB enforces W dimers flanked by either two guards or two data letters. Releasing a single guard costs at least one penalty unit. [Physical bond and full return check](contrib/d5_double_wall_20261219/README.md).

## 2026-12-19 — The qubit energy vertex at 256 sites in odd parity

[Numerical.] The two probe blocks yield smaller estimates .0557 and .0503 on the full grid. Reflection still fails a contraction test. Each of the 27 diagonal tests needs a speed ratio above 4.90 under the positive-mixture assumptions. [All fits](contrib/qubit_energy_vertex_20261219/L256.md).

## 2026-12-19 — Error thresholds for a qubit stress bound

[Proved conditional criterion, numerical application.] At 256 sites in both parities and width eleven, a common speed at unit total charge needs 4.59% corrections on all distances. The weaker stress lower bound ceases to exceed one already at 2.24%, or .649% on the far half. [Error convention and tests](contrib/qubit_current_moments_20261219/REGION.md).

## 2026-12-19 — The even sector also resolves a stronger slow signal

[Numerical.] The two-sided projected second-moment error at $r/L=7/16$ falls from .560 on 128 sites to .090 on 256 sites for the widest filters. The corresponding 256-site odd value is .071. [Full comparison](contrib/qubit_current_moments_20261219/BRANCHES.md).

## 2026-12-19 — Filtered odd-sector transport on 256 qubits

[Numerical.] Widths seven and eleven put the smaller first-moment magnitude near .059. At the longest separation the error with both probes restricted to that branch reaches 7%, with substantially larger errors at shorter separations. [All windows and stress fits](contrib/qubit_current_moments_20261219/SMOOTH.md).

## 2026-12-19 — Dimension tradeoff in a common-speed strip fit

[Proved conditional test, numerical application.] On the 128-site qubit candidate, fitting a common speed to all 27 density and hopping geometries within 5% requires at least one dimension around 5.08 or above. These corrections apply to the three combined Ward signals separately. [Method and qualifications](contrib/qubit_energy_vertex_20261219/COMMON.md).

## 2026-12-19 — Measured strip Ward ratios at 128 sites

[Numerical.] With independent spatial derivatives of the measured two-point function the unit-dimension Ward estimates are .0751 for density and .3184 for first hopping. If dimensions float the fits are sensitive to parameter tradeoffs. [All 27 geometries](contrib/qubit_energy_vertex_20261219/WARD.md).

## 2026-12-19 — A five-state bond constraint for two marker lengths

[Proved, fixed-ring reduction.] One high letter plus four reversible bond entries impose two inert marker lengths and permit ordinary signed and unsigned head walks. The two split-dimer patterns both acquire positive costs. [Proof and enumeration](contrib/d5_bond_marker_20261219/README.md).

## 2026-12-19 — Odd-sector replication of the qubit current test

[Numerical.] On 256 sites both parities give similar fitted speeds, but the held-out slow second moment still misses by 92–113% in the odd sector. The fast error is about 3%. [Data and analysis](contrib/qubit_current_moments_20261219/L256.md).

## 2026-12-19 — A common-speed Ward identity using measured correlator shapes

[Proved, conditional] The [energy insertion](contrib/qubit_energy_vertex_20261219/WARD.md) of a common-speed conformal strip is fixed by the observed two-point function and its endpoint derivatives for primary probes. No Gaussian or reflection-image fit is needed. Both synthetic signs and both dense parity checks pass.

## 2026-12-19 — A diagonal qubit speed test with unknown reflection

[Conditional proof and numerical pilot] [Two diagonal probes](contrib/qubit_energy_vertex_20261219/RAYS.md) need at least a 35% correction to one of their four signals to admit a common speed in the positive-mixture strip model on all 27 geometries tested individually. The pair was selected on this 128-site state.

## 2026-12-19 — A boundary inconsistency in the four-term qubit energy vertex

[Numerical] The [128-site data](contrib/qubit_energy_vertex_20261219/PILOT.md) give fast estimates .328 and .330 but smaller estimates .082 and .029. The positive-sign block fails the reflection check despite small residuals in both shape fits.

## 2026-12-19 — Two distinguishable records are necessary for the specified return

[Proved] [All sixteen source components are detected](contrib/two_rail_turn_20261219/RECORDS.md) by the recorded walks. A scalar plus the desired oriented bilinear forces $\rho=(I+r Z\otimes Z)/4$. No phase of a pure source suffices. This is a restriction on this readout alone.

## 2026-12-19 — A uniform interval entropy theorem through merging crossings

[Proved] [A bounded trace-norm comparison across a cut](contrib/uniform_pencil_20261219/ENTROPY.md) controls definite matrix pencils even as occupied bands merge. The physical four-, five- and six-state recorded models need no extra $\ell g\to0$ condition for readout tending to zero.

## 2026-12-19 — A trace formula uniform through merged crossings

[Proved] [A contour sum of all crossing angles](contrib/uniform_pencil_20261219/README.md) gives the Majorana thermal coefficient without a momentum-separation assumption. The recorded four-, five- and six-state families admit arbitrary varying readout in $\sqrt t/g^2\ll T/\Delta\ll1$.

## 2026-12-19 — Six-state pressure, spectra and physical interval entropy

[Proved in joint limits] The [full-space comparison](contrib/d6_recorded_20261219/MATCHING.md) includes all misplaced markers. For $J^2 t/g^4\to0$ the centred physical trace and levels match the actual quadratic reference with $b=n+4$ origins, also at varying readout.

## 2026-12-19 — Order and momentum copies at fixed couplings for the six-state records

[Proved] [All three schedules](contrib/d6_recorded_20261219/ORDER.md) have physical marker order. At fixed target $n$ the matched model has a cost of order at least $t^2$ on incompatible lengths and exponentially close levels under momentum shifts of $2\pi/(n+4)$.

## 2026-12-19 — A fixed-radius improvement for the recorded chains

[Proved] [Using the exact inverse only on matched tapes](contrib/small_marker_order_20261219/FIXED.md) removes the logarithmic losses from the four- and five-state three-site results at fixed target length. The physical four-state momentum error is bounded by $C t^4 e^{-cL}$.

## 2026-12-19 — A three-point speed test on the four-term qubit chain

[Conditional derivation] A [physical energy between two distant probes](contrib/qubit_energy_vertex_20261219/README.md) measures a matrix linear in the absolute speeds under explicit folded-current assumptions. The contractions pass an independent dense check in both parities. The analysis grid precedes the 128-site pilot results.

## 2026-12-19 — A second-order six-letter recorded band

[Proved] [Two shorter schedules](contrib/d6_recorded_20261219/HIERARCHY.md) retain all the even bands. A $PB\leftrightarrow B1$ term cancels two unwanted marker changes in the second-order model. Penalties now scale as $t^{-2}$ and the data scale is $t^2/4$.

## 2026-12-19 — All even bands in the six-state recorded model

[Proved at leading order] [The two records](contrib/d6_recorded_20261219/BAND.md) select any even $n$ and give $n$ free Majorana modes of each chirality at fixed small readout. The two endpoint profiles differ. A common change of basis proves positivity, with [interval checks](contrib/d6_recorded_20261219/certificates.txt) through $n=16$.

## 2026-12-19 — A physical nearest-neighbour implementation of the recorded two-species source

**[Proved on fixed rings.]** A [new six-state bond](contrib/d6_recorded_20261219/README.md)
changes $APPB$ to $AQ0A$ or $BQ1B$ at order $t^7$.
The two histories cannot interfere because the bit after
Q stays fixed. This realizes the two-species return with
only far turns at order $t^{14}$. It pays for the record
with a larger hierarchy than the earlier six-state trimer.

## 2026-12-19 — The small aggregate qubit error misses a large slow-component error

**[Numerical.]** Projecting the [transport tests](contrib/qubit_current_moments_20261219/BRANCHES.md)
onto each predicted velocity pair gives a strong limitation.
At $L=256,r=88$ the even-state held-out errors are about
3% on the faster pair but 94% and 113% on the slower one.
Removing the slow pair barely affects the total error.

## 2026-12-19 — Even 256-site qubit transport at the preselected distances

**[Numerical.]** At separations 72–88 on the [256-site even
four-term state](contrib/qubit_current_moments_20261219/L256.md), matrix transport
predicts held-out second moments with 3.5–4.5% relative
errors. The best scalar on the test rows has 39–43% errors.
The larger speed estimate continues to drift and the smaller
one depends on position.

## 2026-12-19 — Exponential parity-twist pairing in four small-dimension chains

**[Proved.]** A [two-sign representation](contrib/parity_flux_20261219/README.md)
compares all levels in a fixed low window across a parity
twist with exponentially small errors. It applies to the
mobile six- and seven-state trimers and the periodic seven-
and eight-state wall sectors. In the two models with integer
charge the compared fluxes differ by $\pi$.

## 2026-12-19 — Two-sided qubit correlations improve the transport test while stress estimates drift

**[Numerical.]** In the [128-site even four-term state](contrib/qubit_current_moments_20261219/SMOOTH.md)
the widest two-sided filter gives 3.3–5.8% matrix prediction
errors on second moments versus 55.7–64.4% for the best
scalar. The smaller fitted speeds cluster near .058, but
the separate stress fit is range sensitive. The tests do
not establish two asymptotic modes.

## 2026-12-19 — Spin trace offsets with an occupied background at eight states

**[Proved for the free reference.]** The [zero-mode formula](contrib/d8_torus_20261219/OFFSETS.md)
handles fewer than $2n$ crossings and an occupied cut. The
background $Jr$ shifts one zero-mode coordinate and keeps the
physical charge insertion correct at both ring parities. The
interacting trace conjecture is stated separately.

## 2026-12-19 — An exact fixed-step action on the eight-state wall including charge insertion

**[Proved.]** The [eight-state reduction](contrib/d8_torus_20261219/README.md)
sums out the excited links at fixed small coupling, for all
large space and time sizes independently. The plane fermion
interaction is neutral and $O_s(t^2)$ with exponential weights.
The charge twist on the code has twice the physical angle.
This solves a trace version of defect elimination. The interacting
infrared theorem and an instantaneous reduction remain open.

## 2026-12-19 — More low momenta than the translated copies in the seven-state trimer

**[Proved.]** A [half-charge twist](contrib/d7_trimer_order_20261219/TWIST.md)
with a carrier parity factor gives a variational energy
$O(t^{30}l^2/L)$ for winding $l$. For suitable equal field
and exchange one obtains arbitrarily many $O(1/L)$ momentum
classes even modulo $2\pi/(n+3)$ by choosing a small coupling
before growing the ring. This does not count independent modes.

## 2026-12-19 — Thermal response and growing physical intervals in the seven-state trimer

**[Proved in joint limits.]** At $2n$ simple leading crossings
the [physical trimer](contrib/d7_trimer_order_20261219/BAND.md) has interval
entropy $(n/3+o(1))\log\ell$ on $(n+3)\ell$ sites for
translation-invariant ground states with $\ell(t+1/J)\to0$.
The unrestricted thermal law holds when
$t\ll T/(t^{30}/4)\ll1$. The additive filling differs from
the free one by $O(t+1/J)$ in payload units.

## 2026-12-19 — Fixed-coupling marker order and exact filling in the seven-state trimer

**[Proved.]** On long compatible rings every absolute ground state
of the [seven-state trimer](contrib/d7_trimer_order_20261219/ORDER.md) has material
filling $3/(n+3)$ under strict scalar selection and sufficiently
small fixed coupling. There is a thermodynamic Bragg peak at
$2\pi/(n+3)$ and matching low spectra in translated momentum
sectors up to exponentially small errors. The interacting
central charge remains open.

## 2026-12-19 — Local carrier control for the seven-state trimer with diverging bridge

**[Proved.]** The [local reduction](contrib/d7_trimer_order_20261219/README.md)
controls the unrestricted free energy per site to $O(t^{32})$
plus the gapped-carrier entropy, below the $t^{30}/4$ band
scale at zero temperature. The local count proof charges an
unchanged exterior bridge penalty to the shell. It works on
arbitrary sets and at fixed small coupling.

## 2026-12-19 — The seven-state trimer works at exactly equal field and exchange for every size

**[Proved at leading order.]** For each $n$ and any fixed nonzero
ratio, including one, the [trimer proof](contrib/d7_equal_trimer_20261219/README.md)
gives $2n$ simple Fermi points and excludes every nonzero neutral
resonance at almost every small field with the other controls fixed
appropriately. A delay calculation and a polynomial test function
separate the phases even when the field and exchange matrix is
singular. No interacting stability claim.

## 2026-12-19 — All-order nonresonance for both chiral number-conserving bands

The [seven-state trimer and eight-state wall](contrib/d8_all_orders_20261219/README.md)
exclude every nonzero neutral integer transfer for almost all
leading-band controls. A sum over **all** algebraic roots is
forced, but it changes particle number.

## 2026-12-19 — The parity lattice and the remaining seven-state infrared problem

The [free spectrum](contrib/d7_torus_20261219/OFFSETS.md) has
a zero-mode shift on odd lengths that depends on the $\pi$
Pfaffian. A [fermion-only hypothesis](contrib/d7_torus_20261219/INFRARED.md)
would transfer the Gaussian count to fixed couplings.

## 2026-12-19 — Exact seven-state reduction to weakly interacting fermions

The [finite-torus identity](contrib/d7_torus_20261219/ACTION.md)
sums out all excited labels at fixed coupling, retaining an even
perturbation of size $O_s(t^2)$ about a quadratic pairing transfer.
The remaining fermion infrared problem is open.

## 2026-12-19 — A fixed-time transfer estimate for the seven-state chain

The [two-gap expansion](contrib/d7_torus_20261219/TRANSFER.md)
controls all excited inputs and outputs at fixed couplings on
a selected seven-state wall mask, uniformly in ring length.

## 2026-12-19 — Exponential pairing for the nearest-neighbor six-state model

The [six-state comparison](contrib/marker_exponential_20261219/SIX.md)
now has splitting at most $C\tau e^{-aL}$ in a fixed fraction
of the defect window, uniformly at small coupling.

## 2026-12-19 — Exponential pairing of the low spectrum across physical momenta

A [multiscale estimate](contrib/marker_exponential_20261219/README.md)
bounds the splitting between translated copies by an exponential
in the ring length. It applies at fixed coupling to three- and
four-state three-site chains. In five states the copies are exact.

## 2026-12-19 — Energy and flux on the open qubit chain

An [independent stress test](contrib/qubit_current_moments_20261219/STRESS.md)
separates the second and fourth charge-weighted moments of speeds
under a strip stress-tensor hypothesis. A new transfer scan
filters both spatial coordinates to suppress boundary oscillations.

## 2026-12-19 — Square-root bulk entropy even for exceptionally small qubit ring gaps

[The thermal and counting laws](contrib/qubit_elliptic_20261219/THERMO.md)
hold on the physical nearest-neighbour chain for all elliptic
transfer phases. Entropy per site is of order $\sqrt{T/\Delta}$
and microcanonical log count per site of order $(x/\Delta)^{1/3}$.
At primitive resonance $\Delta$ can be taken equal to the
full weak-coupling kinetic scale.

## 2026-12-19 — Conditional entropy without the open-block ground-state logarithm

[An interval estimate](contrib/qubit_elliptic_20261219/ENTROPY.md)
for the elliptic qubit parents bounds $S(B\mid A)$ by
$C(1+\ell^2 E_{AB})$ on adjacent equal dyadic blocks.
The proof includes irrational phases and arbitrary quantum
states, via a measurement of the preceding block.

## 2026-12-19 — The qubit resonance crossover and its exact level count

[Matching trials](contrib/qubit_uniform_gap_20261219/SEAMS.md)
give the missing upper bounds. On a ring with proper common
divisor $1<g=\gcd(L,m)<m$, the first $g-1$ positive levels
have the extra factor $\min(1,Lr^2)$ relative to the ordinary
scale $r^{2p}/L^2$. All subsequent fixed-index levels have the
ordinary scale.

## 2026-12-19 — First separated time-derivative data on the four-term qubit

[The 128-site pilot](contrib/qubit_current_moments_20261219/PILOT.md)
finds a stable larger transport estimate near 0.31 across
two anchor groups. A matrix fit predicts held-out second
derivatives substantially better than a scalar wave equation.
The smaller estimate is position sensitive and sometimes
imaginary. A second sound mode remains unresolved.

## 2026-12-19 — Uniform weak-coupling gap on open and closing qubit chains

[The two-sided law](contrib/qubit_uniform_gap_20261219/OPEN.md) gives a gap
comparable to $r^{2p}/L^2$ uniformly on intervals and
period-compatible rings, including when $Lr^2$ diverges.
The exponent is $p=1+\lceil\log_2m\rceil$.

## 2026-12-19 — Uniform qubit gap scale on nonclosing resonance rings

[A weighted physical comparison](contrib/qubit_uniform_gap_20261219/README.md)
controls the joint small-coupling, large-length limit.
Nonclosing rings with coprime period and length have gap
$\Theta(r^{2p}/L^2)$ uniformly. For a shared proper divisor
$g$, at most $g-1$ positive levels can be smaller by more
than a constant factor.

## 2026-12-19 — Sharp nearest-neighbour qubit gaps at irrational transfer phases

[The elliptic gap law](contrib/qubit_elliptic_20261219/LOCAL.md) holds for every
invertible diagonalizable rank-one qubit transfer with equal
eigenvalue moduli. The positive gap scales as $L^{-2}$ on open
chains and closing rings. Nonclosing rings have the extra
factor $|1-u^L|^2$ for eigenvalue ratio $u$, including arbitrarily
near rational closures.

## 2026-12-19 — A linear complete-graph gap for arbitrary qubit transfer phases

[The all-pair gap](contrib/qubit_elliptic_20261219/README.md) is linear in length for
arbitrarily placed phases on a bounded circle, even without
repetitions. A symmetric group of centre spins controls all
the remaining spins with a bound independent of their number.

## 2026-12-19 — A fixed-coupling qutrit Bragg peak with polynomial controls

[The uniform qutrit argument](contrib/d3_range3_20261219/ORDER.md)
selects an arbitrary period $n+5$ at fixed couplings with a
positive incompatible-length cost. On the near-threshold schedule
an inverse-polynomial perturbation suffices. This concerns the
marker order. The data dynamics remain open.

## 2026-12-19 — Three-state signed walks select arbitrary payload lengths

[A qutrit on three consecutive sites](contrib/d3_range3_20261219/README.md)
selects all translates of $CC\,10\,\{0,1\}^n\,0$ for every $n$
on compatible fixed rings at leading order. The near-threshold
marker-price width scales as $n^{-2}$. The selected payload
is still flat.

## 2026-12-19 — Projected spectra and finite-size traces on four and five states

[The finite-size comparison](contrib/small_marker_order_20261219/PACKET.md)
transfers all bounded scaled levels and the full centred trace
in a joint limit. It keeps the shared parity projection,
coincident crossings and momentum offsets. On a minimizing
sequence the Casimir offset is $-\pi\sum_i |v_i|/24$.

## 2026-12-19 — Recovering both speeds in an open four-Fermi-point benchmark

[A right-coordinate derivative test](contrib/qubit_current_moments_20261219/OPEN.md)
retains the boundary images and recovers the two signed pairs
with $O(1/L)$ error in an exact calibration chain. At 1024
sites both magnitudes are within 0.003 of their exact values.
The interacting four-term chain needs separate tests of
stationarity and closure.

## 2026-12-19 — A four-probe test for qubit sound speeds from equal-time data

[A conditional moment test](contrib/qubit_current_moments_20261219/README.md) uses
separated physical commutators on the four-term nearest-neighbour
chain. The second moment can reject one absolute speed even
when the probes miss some currents. The first moment alone
can give a spurious split. Direct 12-site checks cover both
parities. Bulk velocities remain open.

## 2026-12-19 — Unbounded moving-interval entropy coefficient on four states

[The entropy proof](contrib/small_marker_order_20261219/ENTROPY.md) gives
$S(b\ell)=(n/6+o(1))\log\ell$ on four or five physical states
with three-site terms, including translation-invariant ground
states and sufficiently cold Gibbs states in the specified joint
limit. The thermodynamic limit can be taken first.

## 2026-12-19 — Thermal coefficient of the four- and five-state payloads

[The full physical free energy](contrib/small_marker_order_20261219/THERMAL.md)
tracks the quadratic theory in a low-temperature window after
the thermodynamic limit. The coefficient counts inverse velocities
including coincident momentum crossings. This holds for both
range-three chains.

## 2026-12-19 — Fixed-coupling marker order on four and five states

[Uniform selection](contrib/small_marker_order_20261219/README.md) holds in both
three-site models at sufficiently small couplings fixed before
the thermodynamic limit. Four states give a physical Bragg peak
with fluctuating markers. Five states give exact periodic W sectors
and a linear price for defects. The interacting charges remain open.

## 2026-12-19 — Uniform local carrier rotations on four and five states

[Two local circuits](contrib/small_marker_order_20261219/ROTATIONS.md)
implement the high-energy and mobile-carrier reductions with
length-independent local bounds for both three-site chains.
The inverse walk remains controlled including the species changes.

## 2026-12-19 — A local order criterion with growing circuit radius

[The surface and localization proof](contrib/small_marker_order_20261219/ORDER.md)
controls a fluctuating marker even with gapless internal spins.
Its bounds lose only powers of the interaction radius, allowing
a logarithmic carrier-path cutoff in the small-coupling limit.

## 2026-12-19 — Pressure transfer with overlapping qubit alignments

[The finite-temperature argument](contrib/qubit_tag_gap_20261219/PRESSURE.md)
bounds the free-energy contribution of all defects at once. Both
new range-eight encodings transfer the full thermodynamic free
energy with an exponentially small error. On rings up to exponential
length the partition-function ratio tends to five.

## 2026-12-19 — Sharp gapped range eight for the seven-state trimer

[Nine eight-bit penalties](contrib/qubit_tag_gap_20261219/SEVEN.md) charge precisely
the trimer's expensive carrier pairs on encoded words. They also pay
for the fast marker exchanges on arbitrary bit strings. The full
range-eight compiler has a uniform gap to the complement.

## 2026-12-19 — A gapped range-eight qubit encoding of the eight-state wall chain

[New diagonal gap costs](contrib/qubit_tag_gap_20261219/WALL.md) separate the
whole complement of the eight-state code at fixed couplings.
The low spectrum consists of five copies of the parent, even
though different word alignments intersect at high energy.
The range is optimal in the exact word class.

## 2026-12-19 — Gap criterion for overlapping word encodings

[A uniform gap criterion](contrib/qubit_tag_gap_20261219/README.md) allows
high-energy strings to have multiple valid alignments. Local
costs, cheap gluing of low words and exact invariance suffice to
separate the whole complement, including on incompatible rings.

## 2026-12-19 — Sharp range eight for both sparse wall encodings

[A shared qubit field and five-bit code](contrib/qubit_sparse_limits_20261219/WALL.md)
give exact Hermitian invariant-space compilers at range eight for
the seven-state trimer and the eight-state wall bond. The lower
bound includes both real and chiral schedules. Ground-sector
selection at this shorter range is a separate question.

## 2026-12-19 — Eight qubits are necessary for the six-state trimer

[A fixed-bond obstruction](contrib/qubit_sparse_limits_20261219/README.md) proves that
the range-eight qubit compiler is optimal among equal-length
computational words for the full six-state trimer, including zero
data exchange. Rotations constrain diagonal energies and identical
local input strings force contradictory transitions.

## 2026-12-19 — Four physical states on three sites give unbounded leading free charge

**[Proved, finite-ring reduction]** A [four-state chain](contrib/d4_range3_20261219/README.md)
uses the same two letters for stationary markers and mobile heads.
Three-site interactions select $n$ bits per $n+6$ sites and give
leading $c_L=c_R=n/2$ for every even $n$. Interval certificates
reach $n=16$. The tuning is severe and the interacting fixed-coupling
charge remains open.

## 2026-12-19 — Both parity sectors show the 256-site qubit quadrature split

**[Numerical]** The [lower-energy odd state](contrib/qubit_pair_matrix_20261219/FITS.md#256-sites-odd-four-term-sector)
also gives lower slopes for the chirality block in every matched
fit. The difference is smaller than in the even sector and the
128-site results overlap. All five matrices are released and
reproduce the archived frequencies. Criticality and locking remain open.

## 2026-12-19 — Five states on three consecutive sites give unbounded leading Majorana count

**[Proved, finite-ring reduction]** The [five-state chain](contrib/d5_range3_20261219/README.md)
implements a recorded two-head source and both selective far turns.
Its leading free theory has $n$ real modes of each chirality,
$c_L=c_R=n/2$ for all even $n$. The spacing proof compares all
sectors. The range is three sites, the hierarchy is severe, and
fixed-coupling infrared matching remains open.

## 2026-12-19 — The 256-site qubit pair fits separate the quadratures in the even state

**[Numerical]** In the [four-term 256-site even sector](contrib/qubit_pair_matrix_20261219/FITS.md#256-sites-even-four-term-sector-and-odd-phase-153-sector),
the chirality block has lower staggered slopes in every matched
anchor/window fit. The separation persists under changes of
geometry and harmonic envelope. This is the higher-energy parity
branch. In the separate phase-1.53 chain the one-body valley sum
predicts the phase drift of both complex pair rows closely.

## 2026-12-19 — Exact quadratic closure of the two-species return

**[Proved, conditional]** The [full two-tape inverse](contrib/two_rail_turn_20261219/EXACT.md)
at finite mixing gives only a scalar and Majorana bilinears.
Its transfer can be asymmetric. A positive symmetric part preserves
the $n$ chiral modes in each direction at small mixing for every
even $n$, under the same source and switch assumptions.

## 2026-12-19 — Two mobile species and a full-rank conditional transfer

**[Proved, effective return]** A [far-end switch on each tape](contrib/two_rail_turn_20261219/README.md)
gives a positive definite transfer for every even length, despite
opposite reading ends. The leading Majorana theory has
$c_L=c_R=n/2$. This requires two separately returning source
orientations and selective switches. A microscopic five-state
implementation and stability at coincident momenta remain open.

## 2026-12-19 — The six-state material response vanishes at fixed coupling

**[Proved]** A [uniform material twist](contrib/marker_order_20261218/FLUX.md)
changes the six-state low spectrum by at most $C\tau e^{-a\sqrt L}$
at fixed momentum. This also bounds the persistent current of each
low eigenstate and controls energy curvature at flux minima.
No gap for neutral data excitations is needed.

## 2026-12-19 — Separating the staggered qubit pairs from a nearby oscillation

**[Numerical]** The [128-site fits](contrib/qubit_pair_matrix_20261219/FITS.md)
keep both normal pair momenta and the one-body valley sum.
In the four-term model, the chirality and two symmetry-matched pair
slopes agree within 0.02 on each primary window. The other
separation-two quadrature peaks near $0.79\pi$. Fit geometry
and window dependence preclude a locking test from these numbers.

## 2026-12-19 — Qubit pair and chirality cross-correlations on 128 sites

**[Numerical]** The [measured qubit matrices](contrib/qubit_pair_matrix_20261219/README.md#compact-measured-data-and-first-cross-check)
resolve both Hermitian pair quadratures. In the four-term chain the
staggered chirality block has second-to-first singular value ratio
below 0.0023 for both windows at all three anchor sets. This concerns
finite window averages. Both independent 128-site contractions
reproduce the archived means and rows within $1.5\,10^{-14}$.

## 2026-12-19 — The physical pair peak in the archived qubit rows

**[Numerical]** Both normal pair distances peak at $\pi$ in
both fitting windows on the archived four-term 128- and 256-site
states. The phase-1.53 256-site pair peaks have fitted offset
about $0.003\pi$, below one full-chain Fourier bin.
[Rows and caveats](contrib/qubit_pair_matrix_20261219/FREQUENCIES.md).

## 2026-12-19 — A full qubit pair-matrix measurement on saved IAS states

**[Numerical protocol]** The completed 128- and 256-site
checkpoints allow normal, anomalous and cross-separation pair
rows, chirality and one-body correlations in the physical axes.
The new contractions pass dense tests in both parities.
[Plan and code](contrib/qubit_pair_matrix_20261219/README.md).

## 2026-12-19 — Polynomial spacing tolerances for the four-state chain

**[Proved]** For target gap $m$ a contact of strength
$1+3/m$ gives independent wall-price and contact tolerances
of orders $m^{-3}$ and $m^{-2}$ and a gap at least $c m^{-4}$.
[Proof and rational checks](contrib/d4_boundary_20261219/POLYNOMIAL.md).

## 2026-12-19 — Four states select one mobile carrier and arbitrary data length exactly

**[Proved]** A one-sided wall attraction binds precisely one
carrier. A five-term nearest-neighbour Hamiltonian of coefficient
ratio three selects $n$ free ordered data bits per cell with a
uniform gap at fixed couplings. The wall-price interval shrinks
exponentially with $n$. Coupling the data remains open.
[Construction](contrib/d4_boundary_20261219/README.md).

## 2026-12-19 — Arbitrary marker spacing with unconstrained data at five physical states

**[Proved, finite-ring perturbation theory]** A five-state
nearest-neighbour bond selects the translates of $WW11\,b_1
\cdots b_n\,00$ for every $n\ge1$, retaining all data words.
The same W moves alone and stays bound in pairs at the relevant
order. Spin coupling and growing central charge are open.
[Bond, proof and checks](contrib/d5_guard_20261219/README.md).

## 2026-12-19 — Uniform interval statistics in the six-state ground state

**[Proved]** In translation-invariant ground states the joint
counts on any $k$ intervals agree in total variation to
$C k t^6$ with those of one common uniform translate of the
ideal pattern. The bound is uniform in lengths and separations.
[Proof](contrib/marker_order_20261218/STRINGS.md).

## 2026-12-19 — Six-state spectral copies in every translated momentum

**[Proved]** Below a fixed fraction of the marker energy,
ordered levels at momenta differing by $2\pi/(n+3)$ pair
within $C\tau e^{-a\sqrt L}$. Phase selection gives $n+3$
distinct infinite-volume ground states with that period.
[Proof](contrib/marker_order_20261218/MOMENTA.md).

## 2026-12-19 — A unit-scale gap for odd carrier parity at six states

**[Proved]** Odd carrier parity costs at least a constant
independent of $t$ on all sufficiently long rings. In any
physical ground state every interval has odd carrier count
with probability at most $Ct^{20}$ uniformly in its length.
[Proof](contrib/marker_order_20261218/PARITY.md).

## 2026-12-19 — Exact material count at fixed coupling in the six-state chain

**[Proved]** For all sufficiently long compatible rings the
ground space has $M=3L/(n+3)$. Changing that count by $k\ne0$
costs at least $\tau(c+g_0|k|)$, giving an interval of conserved
fields with exactly constant ground density of material.
[Height proof](contrib/marker_order_20261218/CHARGE.md).

## 2026-12-19 — Fixed-coupling marker order at six physical states

**[Proved]** On the six-state chain at every even $n$, a
Bragg peak at $2\pi/(n+3)$ survives in translation-invariant
ground-state limits of compatible rings at sufficiently small
fixed $t>0$. Incompatible lengths cost at least $c\tau$ above
the bulk reference. Interacting central charge remains open.
[Theorem and proof](contrib/marker_order_20261218/RINGS.md).

## 2026-12-19 — An energy penalty for a local failure of the six-state pattern

**[Proved]** A clean cut preserves the leading mobile-dimer
return exactly. If no clean cut exists nearby, the accumulated
spacing surplus pays for cutting through the disordered region.
This gives a local defect penalty including an explicit difference
of finite-ring surface energies.
[Proof](contrib/marker_order_20261218/EXCISION.md).

## 2026-12-19 — Local expansion for cuts in the six-state chain

**[Proved]** After isolating the singleton potential and the
zero-turn return, the neutral remainder has exponentially
weighted local norm $O(\tau t^3)$. This bounds changes caused
by a cut independently of the lengths being joined.
[Proof](contrib/marker_order_20261218/LOCAL.md).

## 2026-12-18 — Local carrier control for the six-state trimer

**[Proved]** On every interval $I$ the expected physical
carrier count is at most $C(E+t^{20}|I|)$ for total
excess energy $E$. A local carrier-removal channel proves
the estimate with no bulk error from the exterior. This
verifies the localization part of the marker criterion.
[Proof](contrib/marker_order_20261218/CARRIERS.md).

## 2026-12-18 — A local criterion for marker order with gapless internal spins

**[Proved criterion]** A compressed defect cost on one
block scale and a quadratic bound on the energy of localizing
marker measurements imply a Bragg peak. Three overlapping
intervals per scale give a summable error.
[Proof and hypotheses](contrib/marker_order_20261218/README.md).

## 2026-12-18 — Exact minimum exchange range for all qubit periods

**[Proved]** For adjacent residue swaps the minimum direct
range is always at least $2m+1$, even with unrestricted
spectators. The exact worst-case range is $m+D+1$ or
$3m+1$, with $D$ the next power of two including $m$.
[Formula and checks](contrib/qubit_swap_span_20261218/README.md).

## 2026-12-18 — All three period-three exchanges and the gap-eight shift at range eight

**[Proved]** Range-eight qubit terms produce both long
period-three moves, the short move and the negative of the
gap-eight cost. Two extra order-zero terms act outside the
blockade. [Construction and tests](contrib/qubit_range8_exchange_20261218/THREE.md).

## 2026-12-18 — Clean simultaneous exchange of all four qubit residue labels

**[Proved]** Range-eight qubit jets give both long period-four
exchanges and the missing difference-two exchange simultaneously.
One local correction removes a cross term. This realizes the
leading equal-contact model previously treated as phenomenological.
[Construction and full-spin checks](contrib/qubit_range8_exchange_20261218/README.md).

## 2026-12-18 — Thermal entropy and field response of the simple Jordan qubit chain

**[Proved]** For physical forbidden bra $(0,-1,1,g)$,
$g\ne0$ fixed, the entropy per site has logarithm
$-\sqrt{2\log2\log(1/T)}+O_g(\log\log(1/T))$.
The same leading law controls the low-energy count and
weak-field occupation. This is a nonconformal example.
[Proof](contrib/qubit_jordan_thermo_20261218/README.md).

## 2026-12-18 — Full displaced qubit spectrum has a superpolynomially small gap

**[Proved]** At nonzero slope the sharp logarithmic gap law
holds on the entire leading resonance space, at all periods
and for open, compatible and incompatible boundaries.
The open Jordan qubit chain has the same leading exponent.
[Proof](contrib/qubit_jordan_20261218/EXTENSION.md).

## 2026-12-18 — Sharp logarithmic gap law for the Jordan qubit parent

**[Proved]** On a periodic qubit chain with repeated forbidden
bra $(0,-1,1,g)$ at any fixed nonzero $g$,
$\log\mathrm{gap}=-(\log L)^2/(2\log 2)+O_g(\log L\log\log L)$.
This also describes the single-residue block of displaced
qubit resonance coefficients.
[Two-sided proof](contrib/qubit_jordan_20261218/README.md).

## 2026-12-18 — Cost of mixing qubit residues at arbitrary period

**[Proved]** In the leading resonance model each minimal
mixed gap costs at least $t_m$, and $k$ mixed consecutive
gaps cost at least $t_m m^2 k^3/(6L^2)$ as a form.
This also bounds the strength of local label exchanges
needed to destabilize the clean sectors.
[Proof](contrib/qubit_label_cost_20261218/README.md).

## 2026-12-18 — Period-three binding threshold with both exchange lengths

**[Proved]** For the period-three word model with aligned
exchange phases the sharp threshold is
$2|J|+|J_s|=t\sqrt{152/35}$ at every interior density.
The proof covers dense clusters, with the gap-8 interaction
kept. [Argument](contrib/qubit_exchange_threshold_20261218/THREE.md).

## 2026-12-18 — Exact period-four many-particle exchange threshold

**[Proved]** In the derived period-four word model the binding
threshold is $|J|/t=\sqrt{8/3}$ at every density $0<\nu<1/4$
and grand canonically. The proof controls all particle numbers.
A single minority suffices above threshold.
[Proof and exact trial](contrib/qubit_exchange_threshold_20261218/README.md).

## 2026-12-18 — Complex microscopic qubit detunings through every first resonance

**[Proved]** For uniform nearest-neighbour qubit blockade jets
preserving the vacuum and all singles through the earlier orders,
the full leading interaction is fixed by a moving rank-one bond.
At every period the only extra target-order terms are a scalar
and the projected field, chemical potential and one-step hop.
[Hypotheses and proof](contrib/qubit_jet_hierarchy_20261218/README.md).

## 2026-12-18 — Correction and splitting at noncoprime incompatible lengths

**[Proved]** If $1<g=\gcd(L,m)<m$, the first kinetic coefficient
leaves $g-1$ extra singles. They split exactly two powers of $r$
later. This corrects the earlier assertion that every incompatible
length has the coprime gap exponent. The fixed-$r$ inverse-square
result is unchanged. [Proof and Schur check](contrib/qubit_dyadic_20261218/README.md).

## 2026-12-18 — Exact consecutive-gap potential on qubit resonances

**[Proved]** The remaining leading diagonal costs only consecutive
particle spacings $D<d\le2D$ not divisible by $m$, for
$D=2^{\lceil\log_2m\rceil}$. The full matrix matches eight
independent Schur computations through period 8.
[Formula and tests](contrib/qubit_graph_20261218/POTENTIAL.md).

## 2026-12-18 — Full hopping graph and displacement at every qubit resonance

**[Proved]** A weighted variance recursion gives the complete
leading qubit coefficient at every period. At zero slope it
is the $m$-step hopping graph plus a nonnegative diagonal.
Displacing $q$ by $\alpha r$ gives the compulsory companion
with ratio $m/[2q(1+q)]$ to the hop per unit slope.
[Proof and exact coefficients](contrib/qubit_graph_20261218/README.md).

## 2026-12-18 — Inverse-square gap on all periodic-transfer qubit curves

**[Proved]** At every fixed $r>0$ the exact resonant qubit parent
has gap $\Theta(L^{-2})$ for open chains and both compatible and
incompatible rings. The lower bound uses swaps within residue
classes and an all-pairs estimate on symmetric spin tensors.
[Proof and exact identity tests](contrib/qubit_parent_gap_20261218/README.md).

## 2026-12-18 — Dressing the qubit spin wave at the full kinetic order

**[Proved]** The gap of each exact resonant nearest-neighbour qubit
parent is at most $C_{m,k} r^{2+2\lceil\log_2m\rceil}/L^2$
uniformly in long rings of either compatibility. A finite cluster
correction cancels every lower-order residual exactly.
[Argument and tests](contrib/qubit_wave_20261218/README.md).

## 2026-12-18 — First kinetic order at every qubit resonance period

**[Proved]** On the exact nearest-neighbour qubit parent of
projective period $m$, the first one-particle dynamics on a
sufficiently long fixed ring has order $r^{2+2\lceil\log_2 m\rceil}$.
The gap occurs two orders later when $1<\gcd(L,m)<m$.
A three-site row identity and a
shortest-pair recursion determine the intermediate spaces in all
particle numbers. [Proof and algebra check](contrib/qubit_dyadic_20261218/README.md).

## 2026-12-18 — A vacancy contact rate and single-rank kinetic estimate

[Rank estimates](contrib/vacancy_rate_20261218/) **[proved]**
bound the contact error by every fixed inverse power of $\log(t/J)$
and the localized positive kinetic excess by $o(J)$ at **each**
label, for an unrestricted cover ground state at zero chemical
potential and $L\ge t/J$. The earlier fixed-density result has
wider scope. This does not yet settle separated phase slips in
[#1](https://github.com/jkudlerflam/cd-conjecture/issues/1).

## 2026-12-18 — Actual-bond proof of the fourth-order qubit obstruction

[proved] On the uniform nearest-neighbour qubit blockade branch,
the gap-three and gap-four penalties exhaust the fourth-order
operator on arbitrary superpositions. A moving rank-one bond
matches all remaining microscopic coefficients through the
needed orders. The [proof](contrib/qubit_fourth_20261218/README.md)
upgrades the December 11 numerical identity for general jets.

## 2026-12-18 — Thermal transfer for the short qubit compilers

[proved] At qubit ranges 8, 9 and 10 the full pressure agrees
with the shifted parent per word up to $O(T e^{-g/T})$ per site,
where $g$ is the existing gap bound. This transfers the six-state
moving thermal window at range eight. [Proof](contrib/qubit_pressure_20261218/README.md)

## 2026-12-18 — Positive kinetic excess on a growing material window

[Vacancy excess](contrib/vacancy_excess_20261218/) **[proved]**
gives $o(J)$ positive particle and hole excess per label in every
$\sqrt{t/J}$-sized window of an absolute cover ground state, for
$L\ge t/J$ and zero chemical potential. A separate matrix-weighted
contact cancellation works at fixed interior density. The cost of
two distant ends of a translated pattern in
[#1](https://github.com/jkudlerflam/cd-conjecture/issues/1) is still open.

## 2026-12-18 — Range-eight qubit compiler with a uniform gap for five and six states

[proved] Three data bits excluding prefix 01, followed by suffix
01, give six codewords. Every six-bit factor fixes the phase.
Seven-bit penalties and eight-bit gates attain the generic
codeword lower bound with a uniform gap for both $d=5,6$.
[Proof and exhaustive checks](contrib/qubit_eight_20261218/README.md)
This gives a range-eight qubit implementation of the six-state trimer.

## 2026-12-18 — Six-state physical entropy with the thermodynamic limit first

[proved] In translation-invariant six-state ground states
$S(b\ell)/\log\ell\to n/6$ for $\ell\to\infty$ and
$\ell(\sqrt t+1/J)\to0$, without an upper bound on ring length.
The result extends to low-energy mixtures and Gibbs states for
$\ell T/\Delta\to0$. This still varies the Hamiltonian.
[Proof](contrib/d6_entropy_20261218/README.md)

## 2026-12-18 — Thermodynamic six-state energy and thermal response

[proved] With the thermodynamic limit taken first the unrestricted
six-state free energy per cell equals the explicit scalar plus the
spin-code term to $O(\Delta t+T e^{-c\tau/T})$, where $\Delta=h^2t^{25}$.
This gives the physical thermal coefficient for
$\sqrt t\ll T/\Delta\ll1$ and ground density $O(t^6)$ of local
marker errors. [Proof](contrib/d6_pressure_20261218/README.md)
Fixed-coupling marker order and infrared charge remain open.

## 2026-12-18 — Uniform carrier elimination in the six-state chain

[proved] The unrestricted six-state energy and pressure now reduce to
the neutral operator with the exact two-carrier inverse, with error
$O(t^{27})$ per site plus a thermal carrier term $O(T e^{-c/T})$.
The estimate is uniform in length, below the $t^{25}$ band scale.
The neutral operator still contains mobile markers.
[Proof](contrib/d6_uniform_20261218/README.md)

## 2026-12-18 — Six-state entropy and ordered levels on growing rings

[proved] For the six-state trimer, each level in the low packet
has error $O(Jt)$ in band units on a ring of $J$ cells for $Jt$
sufficiently small. For even $J$ the physical interval entropy
satisfies $S/\log\ell\to n/6$ when $\ell(\sqrt t+1/J)\to0$
and $\ell\to\infty$ in a symmetry-invariant ground state.
The scaled spectrum and torus traces follow when $J^2t\to0$.
[Simultaneous limits](contrib/d6_packet_20261218/README.md)

## 2026-12-18 — A local vacancy estimate at arbitrary material rank

[Tagged contact](contrib/tagged_vacancy_20261218/) **[proved]**
gives the weak-coupling free contact at each specified bond of an
arbitrary bounded array, jointly with any bounded internal observable.
There is no volume restriction on $LJ/t$. Exact common-exterior
comparisons now exclude arbitrarily long wrong cells at $d=24$
and control retileable clusters. Separated phase slips in
[#1](https://github.com/jkudlerflam/cd-conjecture/issues/1) remain open.

## 2026-12-18 — Frozen histories at real moving cutoffs

[Reference transfer](contrib/frozen_reference_20261218/) **[proved implication]**
supplies the extra step in [#5](https://github.com/jkudlerflam/cd-conjecture/issues/5).
From the actual-flow estimate in PSS Proposition 5.3 it obtains exponentially
decaying plane beta functions with only the quartics or both quartics and
velocities frozen. A weighted kernel contraction controls all field degrees.
An optional two-step Gaussian identity transfers actual fixed-metric
trajectories. The reference result leaves lattice and finite-size matching open.

## 2026-12-18 — Six physical states with unbounded leading Majorana count

[proved] A [six-state trimer](contrib/d6_trimer_20261218/README.md)
has leading free $c=n/2$ for every even $n\ge2$ and selects its
spacing in finite-ring perturbation theory. A virtual turn replaces
a second marker level. The 12-, 16- and 20-bit rational centers have
no accidental momentum relations of any order. The coefficient
hierarchy is severe. Fixed-coupling marker order and the interacting
charge remain open.

## 2026-12-18 — A fixed-marker pin bound and exact pressure inversion

[Issue 4 review](contrib/marker_pressure_20261218/README.md) **[proved]**. For every positive marker count the normalized physical and rooted traces differ by at most a boundary factor controlled by the marker hopping. The full finite-alphabet physical pressure is the unique interior zero at every positive temperature. A single length-tilt expansion suffices for the thermal coefficient at a differentiable, positive-density ground point above the marker-free pressure.

## 2026-12-18 — All even sizes and all-order momentum independence at seven states

[proved] The same [fixed-wall bond](contrib/d7_majorana_20261218/README.md)
has leading free $c=n/2$ for every even $n\ge2$. Almost all controls
in the open region give a polynomial lower bound against every nonzero
integer momentum relation. The original rational centers at $n=14,16$
also have no accidental relations of any order by a modular check.
These conclusions apply to the leading band. [Proofs](contrib/d7_all_even_20261218/README.md)

## 2026-12-18 — Seven-state physical entropy and a uniform few-wall comparison

[Joint scaling at d = 7](contrib/d7_scaling_20261218/README.md) **[proved]**. The physical entropy coefficient on growing intervals is $n/6$ for $\ell t^2+\ell/J\to0$. A parity-only version of the energy estimate gives the thermal coefficient for $t^{12}\ll T_{\rm th}\ll t^{10}$ and the scaled spin spectrum for $Jt^2\to0$. The few-wall margin now has independent length and coupling thresholds. The entropy count uses $(b+1)W$ for marked length.

## 2026-12-18 — Ten-letter massive matching and the exact physical trace

[Issue 2 review](contrib/c47_matching_20261218/README.md) **[proved]**. The C47 finite cells meet the symmetry, reduction and coefficient hypotheses for sufficiently small fixed coupling. A direct connected expansion gives a quadratic bound in off-diagonal leakage and an exponentially small thermal correction. Inclusion-exclusion removes the unused Fock states before logical tracing. The XXZ infrared question remains open.

## 2026-12-18 — Seven-state fixed walls with arbitrarily many leading Majorana modes

[proved] For every prime $p>41$ a new bond with $n=p-1$ interior bits selects
the intended spacing on sufficiently long compatible rings at fixed couplings.
Its leading theory has free $c=n/2$, with no accidental quartic momentum
coincidences. The wall-sector comparison also controls pressure. Examples
at 14 and 16 bits give leading $c=7,8$. The fixed-coupling interacting
charge remains open. [Proof and certificates](contrib/d7_majorana_20261218/README.md)

## 2026-12-18 — Growing intervals and the two-sided thermal window at d = 8

[Simultaneous limits](contrib/d8_scaling_20261218/README.md) **[proved]**. The physical entropy on $\ell$ cells has coefficient $F_n/3$ for $\ell\to\infty$, $\ell/J+\ell t^2\to0$. The full-chain pressure and entropy match the leading band for $t^{14}\ll T\ll t^{12}$. If $Jt^2\to0$, the low spectrum and centered torus trace agree with the free spin code including the translation multiplicity. The fixed-coupling infrared problem remains open.

## 2026-12-18 — Eight-state thermal wall selection

[Gibbs comparison](contrib/d8_gibbs_walls_20261218/README.md) **[proved]**. The pressure error from summing all wall patterns is exponentially small as temperature falls at fixed couplings. At fixed aspect ratio the full trace is the one-pattern trace times the translation multiplicity, up to an exponentially small relative error. This covers both scalar prescriptions with unit termination and any fixed positive reweighting of the right pin.

## 2026-12-18 — The missing eight-state cubic field

[Exact calculation and diagnostic](contrib/d8_cubic_20261218/README.md) **[proved]**. At order $t^{15}$ the emitting flanks see the adjoining payload bits. For the two-orbital example at $t=10^{-4}$, no uniform field yields four simple crossings in the order-15 one-particle symbol. One additional physical pin projector and a field shift restore four there. The fixed-coupling many-body limit remains open.

## 2026-12-18 — Stronger costs for short defective port runs

[Proved with exact finite certificates](contrib/demonstrator_selector_20261218/README.md) Overlapping three-port tests raise the defect costs per site in a wrong run to 0.009 and 0.0115 for ten and thirteen letters. The pressure bound also improves. An all-charge-block diagonalization reproduces the corrected [two-flavour data](contrib/routeA_demonstrator_n2/data/selector2.json) from [issue #3](https://github.com/jkudlerflam/cd-conjecture/issues/3). See REPORT §9.251.

## 2026-12-18 — Ground sectors and thermal defects in both port demonstrators

[proved] The ten- and thirteen-letter bonds select exactly the three period-three
type words on compatible rings through λ = 0.15 and 0.2 respectively.
A comparison retaining the interacting good runs works even for a single
local defect. The unrestricted and selected free energy densities differ
exponentially little at low temperature. The Virasoro charges remain numerical.
[Proof and certificates](contrib/port_selector_20261218/README.md) · [Issue 3](https://github.com/jkudlerflam/cd-conjecture/issues/3)

## 2026-12-11 — Qubit compiler range cut to 9 (d=7) and 10 (d=8), matching the codeword lower bound

The d=7 trimer and d=8 wall families now compile exactly to one-site-invariant physical qubits at range 9 and 10
(previously 13 and 14). A plain diagonal penalty on illegal windows, Lam > 4 x bandwidth, gives a uniform gap even
though it does not commute with the data term. A computer-assisted lower bound shows that no exact codeword compiler
of bonds in general position does better (r >= 9, 10). Entangled block encodings still need word length >= 6.
Adversarially checked; no human review.
[Summary](contrib/qubit_range_shrink_20261211/README.md)

## 2026-12-11 — d = 4 nearest-neighbour starting points: nothing above c = 3

A literature survey and ED/DMRG scans of symmetric d = 4 NN families (spin-3/2 SU(2), spin–orbital SU(2)×SU(2), Z4
clock/Ashkin–Teller, XXZ ladders, anisotropic SU(4), Jordan–Wigner free fermions) found no c > 3 and no c rising with a
parameter. Free fermions with 4 Majoranas per site have c ≤ 2. The only ring reading above 3 (c_half = 3.25 at a
spin-3/2 edge point) is a finite-size effect: open DMRG to L = 32 reads below SU(4), and it is interpreted [heuristic] as a precursor of a
high-spin level crossing. The Sp(4)
integrable spin-3/2 point reads c ≈ 3, not 2, and the zero-parameter chain 4(S·S)(T·T) is a clean c = 3 point.
[Summary](contrib/d4_starting_points_search_20261211/README.md)

## 2026-12-11 — Order-4 loophole for mobile qubit labels: closed for uniform nearest-neighbour jets

The one route left open by the mobile-labels study, detunings that enlarge the order-4 constraint space, does not
exist on translation-invariant nearest-neighbour qubit chains. The order-4 operator on the gaps-≥3 space is exactly
c3 D3 + c4 D4, and X3 − X4 equals the gap-2 penalty, so removing one penalty switches the other on. Three independent
codes and an exact-diagonalisation check agree; labels first exchange at ε⁸ (−t). An adversarial review found a period-2
enlargement, which has no residue labels and is d=4 when blocked.
[Summary](contrib/qubit_order4_loophole_20261211/README.md) · REPORT §9.243

## 2026-12-11 — Unbounded c at d = 4 nearest neighbour: no family, class-restricted obstructions, a new requirement

A five-agent attack on d = 4 nearest neighbour found no growing-c family and no general no-go. Proved: classical d = 4
faces (27007 classified) have at most 7 particle species, though word payloads between walls can carry growing label sets
(audit item 8); quadratic fermions have
c ≤ 2 at d = 4; the d = 7/8 wall mechanism cannot be ported to d = 4 within its letter-role class, because aligned
readout needs a traversal letter that d = 4 cannot supply. A two-leg qubit ladder of period-4 rank-one parents makes
residue labels pass each other at the order of the hop, meeting the exchange requirement that single-leg qubit chains
fail, but the labels demix: like labels are energetically preferred. This adds a requirement for any label mechanism.
[Summary and open leads](contrib/d4_nn_unbounded_20261211/README.md) · REPORT §9.242

## 2026-12-10 — Independent review of the qubit compiler

An independent AI review (proof referee, own numerics, adversarial pass) finds the qubit compilation theorem of
REPORT §9.240 correct on rings with $\ell\mid L$, $L\ge2\ell$, and sharpens its floor to the exact value
$(\ell+1)K+E_0^{\rm open}(N-1)$. It corrects the framing: the "if and only if at $d\le8$" sentence holds in one direction
only, incompatible rings are macroscopically degenerate rather than conformal, and the compiled chain freezes codeword
positions, so by the project's frozen-cell convention it is akin to blocking. [Review](contrib/qubit_compiler_review_20261210/README.md) · REPORT §9.241

## 2026-12-10 — Unbounded c on physical qubits reduces to d = 8 at range 16

Any one-site translation-invariant nearest-neighbour chain on $\mathbb C^d$ can be rewritten exactly as a chain of
physical qubits with one-qubit translation symmetry, by spelling each site as a codeword from a cross-bifix-free binary
code of length $\ell$. The qubit Hamiltonian has two kinds of terms on at most $2\ell$ consecutive qubits and one free
penalty $K>0$. On compatible rings its spectrum below $E_0+K$ is exactly $\ell$ copies of the parent's, so the central
charge per pure vacuum is the parent's. Eight codewords fit in $\ell=8$, so the $d=7$, $d=8$ and modified $d=9$
unbounded-$c$ families become qubit families of fixed range 16 (18 for $d=9$), with exactly the parents' open infrared
steps. The $SU(N)$ chain gives an unconditional qubit example with $c=N-1$ at range about $2\log_\varphi N$. The strictly
nearest-neighbour qubit question is unchanged. [Theorem, checks and nearest-neighbour outlook](contrib/qubit_fixed_range_compiler_20261210/README.md) · REPORT §9.240

## 2026-12-10 — Exact check of the quartet-locking calibration

The one-mode analogue that converts the measured quartet coupling into a locking length at the phase-1.53 qubit bond is
the integrable XYZ chain. Baxter's exact solution reproduces its DMRG soliton mass at g = 0.2 to four digits
(0.07978 against 0.0798) and shows that the assumed power-law mass law overstates locking lengths by 2.4 to 2.7% over
the calibration range. The phase-1.53 bound becomes 6678 to 19133 sites against the 273 needed, so the conclusion of
REPORT §9.224 is unchanged. The operator identification and the transfer of the first-order amplitude from analogue
to qubit chain remain untested. [Exact evaluation and rerun](contrib/xyz_exact_calibration_20261210/README.md) · REPORT §9.239

## 2026-12-07 — Seven-state criticality and translation-related vacua

One physical imaginary exchange separates every pair sum in the seven-state
trimer's $n$-channel leading band for every $n$. A simple tied-coefficient
rule gives 32 channels and 2,080 separated sums at $D=1089$. At fixed
couplings a momentum separated from the absolute ground momentum lies
within $O_n(t^{28}/L)$ of the ground energy. The $n+3$ predicted
translation-related vacua still require a thermodynamic order test.
The cross-family review proves ground-sector selection for the original
frozen nine-state members and shows why a perfect period in the occupied
sequence can give zero physical Bragg weight in a free vacancy sea.
[Seven-state result](contrib/d7_trimer_translation_20261207/README.md) ·
[Mechanism comparison and exact examples](contrib/unbounded_c_translation_review_20261207/README.md)

## 2026-12-07 — Arbitrarily many leading modes with seven physical states

A three-marker seven-state bond has exactly $n$ simple Fermi pairs for
every $n$ in its selected finite-ring limiting code. The real band has
coincident opposite-pair sums and its perturbative threshold can depend
on ring length. A separate eight-state family now has all-size
nonresonance, fixed-coupling ground-sector selection, and uniform local
matching through the first band order. An explicit equal-walk 40-bit
member has at least 16 nonresonant modes. On the older seven-state
construction, one added projector reaches six nonresonant modes at both
six and seven bits. The fixed-coupling microscopic CFT remains open.
[Findings, Hamiltonians and certificates](contrib/small_d_campaign_20261207/README.md)

## 2026-12-07 — Can a strictly nearest-neighbour qubit liquid double its period?

A uniform qubit interpolation starts at an unbroken critical Ising point and reaches the four-term staggered-chirality candidate. The thermodynamic count of two vacua and $c=1$ per vacuum remains open. In an exactly soluble Ising–DM path the Néel order disappears when the gapless Fermi sea forms. A separate proof classifies every strictly conserved two-site observable that could mark the enlarged cell. The two-valley and dilute-hole calculations test mechanisms with fluctuating cell order. [Research guide and periodic-ring checks](contrib/qubit_strict_doubling_20261207/README.md)

## 2026-12-07 — Enlarging a qubit cell increases its central charge

A uniform finite-range qubit Hamiltonian selects a three-site cell with two positions for an internal wall, or a four-site cell with three positions. Exchanging those positions gives the fundamental $SU(2)$ and $SU(3)$ chains, with $c=1$ and $c=2$ in each pure vacuum. The longest microscopic term spans ten sites. A comparison with every other wall pattern establishes the change of ground sector. The strictly nearest-neighbour qubit question remains open. [Hamiltonian, proof and figure](contrib/qubit_wall_spacing_20261207/README.md) · REPORT §9.235

In a second construction the cell doubles from three qubits to six and carries two independent critical Ising chains. The interval entropy gives $c=1/2$ and $c=1$ in the respective pure vacua. A third example starts from an unbroken $c=1$ liquid and selects a seven-site cell with $c=2$ in each of seven vacua. Their longest terms occupy 14 and 16 consecutive qubits. [Ising doubling and entropy figure](contrib/qubit_wall_spacing_20261207/DOUBLING.md) · [Ordering from an unbroken liquid](contrib/qubit_wall_spacing_20261207/FROM_UNBROKEN.md)

Retaining just one exchange spacing gives a family at $d=2$ with primitive period $p$ and $c=p-2$. The interaction spans $2p+2$ consecutive qubits and grows with the period. [Proof for every period](contrib/qubit_wall_spacing_20261207/README.md#arbitrarily-many-modes-if-the-microscopic-range-can-grow)

## 2026-12-07 — Translation symmetry breaking and central charge

The collaborator guide derives the entropy of a superposition of translated frozen cells. With nine data sites per cell, ten distinguishable cell origins add $\log 10$ to the mean sector entropy for equal weights. A stable nine-mode liquid would give $c=9$ within each translated sector. The guide also collects the finite-ring vacuum checks for the qubit candidate at hopping phase 1.53 and the search for a period-two qubit liquid with $c=1$. [Guide and reproduction commands](contrib/translation_breaking_and_c_20261207/README.md)

## 2026-12-07 — Ising deformation and unpinned staggered-chirality correlations

A uniform nearest-neighbour qubit interpolation links an exact critical Ising
point to the four-term staggered-chirality candidate at field 1.755. Periodic
rings support a gapped Néel doublet along the way. At the candidate endpoint,
unpinned chains show positive staggered chirality correlations out to 40
sites. The effective open-chain entropy slopes at bond dimension 128 are
3.06 and 2.60, whereas the infinite-chain estimate is near 1.1. Pinning the
ends gives a central response that changes sign with the pin strength on
these sizes. The infrared central charge and vacuum count remain open.
[Ising interpolation](contrib/qubit_chiral_unpinned_20261207/ISING_PATH.md) · [Unpinned results](contrib/qubit_chiral_unpinned_20261207/README.md) · [Boundary fields](contrib/qubit_chiral_unpinned_20261207/boundary/README.md)

## 2026-12-07 — Finite-ring vacuum check for the qubit candidate

At hopping phase 1.53, the microscopic qubit chain has one numerical ground
state on every ring of length 6 through 16 at both studied fields, after
comparing every momentum and both parities. A single two-component Luttinger
liquid predicts one bulk vacuum. Thermodynamic uniqueness remains open.
[Ring spectra and comparison with the collaborators’ notes](contrib/qubit_vacua_20261207/README.md)

## 2026-12-04 — Eight physical states support a diverging leading-mode count

A two-state wall and six bulk levels give a one-site translation-invariant
nearest-neighbour bond. In the periodic wall sector the leading band has
at least $(0.478072\ldots-o(1))n$ distinct simple Fermi pairs at $n$
interior bits. The exact finite-rail count at ten bits is twelve Fermi
points. With one extra imaginary data exchange, an eleven-bit member
has eighteen simple points and 171 distinct pair sums. A boundary
potential selects the target spacing at scalar order. Uniform selection
as ring length grows, all-size nonresonance and interacting infrared
matching remain open.
[Proof and certificates](contrib/d8_wall_band_20261204/README.md) · REPORT §9.231

## 2026-12-04 — An unbounded family at one local dimension extends to every larger dimension

Every critical nearest-neighbour bond at physical dimension $d_0$ has
a one-site translation-invariant extension to every integer $d>d_0$
with the same low-energy spectrum. A sector with $m$ added-state sites
costs at least $m\Delta$ above the original ground energy on every ring.
An unbounded family therefore carries over member by member with all its
original central charges. [Proof](contrib/dimension_monotonicity_20261204/README.md) · REPORT §9.230

## 2026-12-03 — The periodic head-wall chain keeps its modes only by super-exponential tuning

On a periodic seven-letter typed-transit chain with walls made from the head letter, the leading
band (the coefficient of 1/D_b², which wall conversion sets) reaches the maximal 2(n−1) simple
Fermi points at n = 3 and 4, with exact certificates and distinct pair sums. The count cannot exceed
2(n−1) at this order: hand-offs are impossible, so the transfer reaches only neighbouring cells and its
last column vanishes. Every intercell hop goes through the same port pair at one junction, so the
transfer is nearly rank one (singular values 1, 8e-4, 3e-7 at n = 4, reaching about 3e-17 at n = 7).
Each further mode needs one more harmonic cancelled: the background window is about 1e-6 at n = 3 and
1e-15 to 1e-12 at n = 4, with velocities 1e-5 and 1e-12 of the largest hop. The walls therefore remove
what typed transit was meant to supply. The modified d = 9 chain remains the smallest d with a proof of a
diverging leading-mode count. [Periodic head-wall chain](contrib/d7_periodic_wall_20261203/README.md) · REPORT §9.229

## 2026-12-03 — The Rényi-2 twist argument for the velocity-weighted bound, made exact, does not close it

The heuristic was: two ring ground states side by side are a sharp replica twist of energy
at most 4M, a twist of width ε costs about c v/ε, so A ≲ M ε. The lattice part is now exact.
Moving the seam equals swapping an interval, so the purities are the momentum distribution
of the seam state, and every momentum carries the same seam energy q_L/L. In the infrared
one length, the Rényi-2 length, fixes the seam overlap, the seam levels (weight c_a/4 at
2πv_a/L) and the cost c/(4τ) of a cooled seam, checked on XX to six digits. The precise
inequality is c v̄_g ≤ 4e q ε_* ≤ 16e M ε_*, with v̄_g the geometric mean velocity and ε_* a
time-like resolution length defined from the cooled seam (0.177 sites for XX). It does not
give A ≤ C(d) M, because ε_* is not bounded in terms of d: for XX in a field it grows like
0.13/sin k_F while A/M → 0, and for XX stacked with a nearly critical Ising chain the
ground-state Rényi-2 length tends to zero at fixed A. The C125 countermodel passes every
inequality that can be evaluated in it. What remains is a necessary condition: a chain
with A > C M needs a fast sector whose twist crossover exceeds C/(16e) sites.
[Derivation and checks](contrib/twist_velocity_bound_20261203/README.md) · REPORT §9.228

## 2026-12-03 — Five leading modes certified on the original seven-bit bond

Retuning the original carrier mass and weak controls gives ten simple Fermi
points in one band at seven bits. All 55 unordered pair sums are distinct,
with minimum chord above 0.00501. A three-control retuning gives four modes.
A neighborhood in the mass and four real controls excludes six modes
for arbitrary imaginary swaps. At mass 2 the same exclusion holds for
all fields and both swap amplitudes when the swaps are purely imaginary.
Six modes elsewhere with the original controls remain open.
[Inputs, certificates and scope](contrib/d7_seven_bit_retuning_20261203/README.md) · REPORT §9.227

## 2026-12-03 — Audit of the seven-state obstructions

The two six-bit inputs used in the seven-bit extrapolation have ten simple Fermi points each. Keeping only the proposed
dimer hoppings gives zero at both inputs, even with all physical fields and swaps
retained. The mirror identity holds, while the total crossing count with all controls
remains open. For the typed-transit variant, an independent proof gives 2(n−1)
crossings with multiplicity under inert walls and suitable backgrounds. All eight
finite nonresonance certificates pass. A charged wall made from the head letter
generates a competing internal hop on the open two-cell segment at every fixed
n≥2, with unrestricted wall motion. Its inverse-square wall-penalty coefficient
is nonzero. A microscopic unbounded-c result at d=7 remains open.
[Current assessment](contrib/d7_obstruction_audit_20261203/SUMMARY.md) · [Audit and checks](contrib/d7_obstruction_audit_20261203/README.md) · REPORT §9.226

## 2026-11-30 — Why the seven-state rail stalls, and what a growing d=7 band would need

The original seven-state bond has no structural reason to grow its mode count. Both
carriers of a pair start at the same junction, so the cell-to-cell transfer is a positive
Gram matrix read in mirror order. A dimer approximation suggested separate tuning
for each pair. The December 3 audit tests that approximation on the finite witnesses.
The sampled even sizes and masses have zero net endpoint flow at zero background.
The uniform-field grid found at most four Fermi points.
A new rule table on the same seven letters makes one carrier cross its whole cell first,
which moves its base by one cell. If the cell walls were inert this gives 2(n−1) Fermi
points at every n (proved; certified n = 3..10 and re-verified). Walls made from the head
letter leak once charged, by 8 to 14 orders of magnitude at n = 2, 3, so this is not a d = 7
result. The modified d = 9 family remains the smallest d with an all-n leading-band proof.
[Analysis](contrib/small_d_unbounded_20261130/README.md) · REPORT §9.225

## 2026-11-29 — Growing the seven-state family

Five continuing teams investigated larger cells, arbitrary-size crossing
arguments, alternative clocks, microscopic matching and simpler physical
coefficients. A new variational comparison selects the intended cell
length at a nonzero port on compatible rings with the illegal-pair penalty
set to zero. Exhaustive finite-ring checks include all 117,649 states at
six sites. The original bond now has ten simple crossings at n=6.
One extra diagonal projector yields ten at n=5. Both five-mode
certificates separate all 55 momentum pair sums. The original n=4
and n=5 bonds also have eight-crossing examples. At mass two,
separate algebraic witnesses through n=20 show that
simple crossings can be perturbed off exact pair-sum coincidences with
the physical background controls. The same seven states give a separate
construction with exactly two nonresonant modes for every n≥3, with a
uniform pair-product margin and exactly equal swap magnitudes when n
is divisible by four. A real six-flavour member with weak ratio 18.27
retains ten crossings. All ten off-diagonal transfers between its five
resonant opposite-momentum pairs are present at order $\lambda^2g^4$. At
three flavours an audited six-root example has a weak real coefficient
spread below 1.65, and another ties both swap phases with integer
amplitudes and spread 98/47. The full microscopic bond still spans a
large range of energies. [Round overview](contrib/d7_campaign_20261129/README.md)

## 2026-11-28: first results from the five unbounded-c teams

The [monitored synthesis](contrib/unbounded_c_campaign_20261128/FIRST_RESULTS.md)
records new physical-d=7 chiral two- and three-flavour leading-band seeds:
full-Fock matching and exact root/pair-sum checks pass, but arbitrary n and
microscopic CFT matching remain open. A separate team independently checked
the seed and showed that reflection positivity alone cannot exclude smaller
alphabets. The d=9 team sharpened the finite Gaussian and actual L1-readout
bounds. IAS reproduced the d=9 calibration and extended the original d=10
vacancy response through N=14 (20,058,300 states), with residual below 9e-13.
The balanced-defect source calculation also gives a much smaller adverse
second-order bound, with higher connected terms still unresolved. All
five managers launched two researchers and a dedicated auditor; follow-ups
have passed n=3 with independent LL/RR coefficients and completed the
measured N14 continuation. The complete connected d=9 fourth-order model
now matches the 84,672-state three-cell calculation within its numerical
resolution; a prior high-precision source fix reproduces the saved roots.
All five first rounds and selected follow-ups are published, with no
campaign cluster jobs still running. No unbounded-c or minimal-d theorem
is claimed (REPORT §9.221).

## 2026-11-28: five teams for fixed-d unbounded central charge

The [new campaign](contrib/unbounded_c_campaign_20261128/README.md) reviews
the d=9 frozen and d=10 mobile candidates and deploys five manager chats:
smaller alphabets, scoped minimality arguments, modified-d=9 infrared
matching, d=9 numerical validation, and original-d=10 mobile response.
Each manager is assigned two researchers and an independent audit agent;
IAS pilots and regular GitHub synchronization are authorized. The
[registry](contrib/unbounded_c_campaign_20261128/REGISTRY.json) records
the chats. This is a deployment and overview, not a minimality theorem
or an established microscopic unbounded-c result.

## 2026-11-26: V/Δ = 8 rerun on the tuning condition

[Numerical.] The [rerun](contrib/vdelta8_rerun_20261125/README.md) puts the V/Δ = 8 member of the family on its
tuning condition at the physical chemical potential (|w|/|t₂| = 1.003, n = 0.195). Converged open chains (χ = 768,
both parities) read c(64 → 128) = 2.05, 2.35 and c(128 → 256) = 2.50, 2.44. The exact c = 2 control reads 1.95 and
1.89 at the same sizes. The old infinite-chain code reproduces its low slope (1.4 to 1.6) at the tuned bond, but it
reads 2.2 to 2.4 on the c = 2 control. Its states carry a time-reversal-odd pair condensate. A new charge-four
anomalous correlator shows that particle number is not emergent at V/Δ = 8: it reaches 0.89 to 0.94 of the
number-conserving one at r = 128 and does not fall with L. At V/Δ = 40 it is 16 to 17 times smaller, and both grow
as r^0.5 to r^0.6. Read with first-order perturbation theory, as calibrated on an XY chain [heuristic], this makes the
quartet relevant (x₄ ≈ 1.2 to 1.5), with a locking length of about 100 sites at V/Δ = 8 and an extrapolated 10⁴ at
V/Δ = 40. The c > 2 open-chain readings are not explained. L = 512 at V/Δ = 8 would decide (REPORT §9.223).
## 2026-11-26: the quartet does not lock at the phase-1.53 bond

[Physics level.] A cosine of dimension x whose operator carries momentum q locks only if q < 2xM, with M its
soliton mass, so at the phase-1.53 bond the quartet would need a locking length below 273 sites. The anomalous pair
correlator is first order in the quartet coupling. Calibrated in an exact one-mode analogue and measured at that bond
(L = 128, both sectors, data from the V/Δ = 8 rerun session), it gives a locking length of 6900 to 19600 sites, with
a coupling 5 to 15% below the symmetric line's. Pair exponents at L = 64 to 256 agree independently. c_two
cannot decide it, because a phase locked with free ends raises c_two. An earlier c_two-based version of this
result, never pushed, is withdrawn. The symmetric line itself probably locks beyond about 10⁴ sites
([contribution](contrib/quartet_lock_bound_20261125/README.md), REPORT §9.224).

## 2026-11-25: quartet estimator calibration and IAS pilot

[Numerical.] The [quartet study](contrib/quartet_typhon_20261125/README.md)
reproduces the six-file table exactly but finds a large filtering bias:
the published 48-site procedure fits an exact asymptotic p=4 two-boson
control as p=5.381 over r=32–56. Forward-filtered fitting repairs that
calibration; operator/envelope dependence still prevents a replacement
charge-four dimension. Thus the earlier x4≈2.05±0.2 is not a calibrated
estimate. Dense Hamiltonian, field, gauge and extended-correlator checks
pass. IAS pilot **17764244** completed in 50:58 and saved an unconverged
L128 chi256 checkpoint; chi384/512 were not reached. The h=1.772 control
matched same-chi entropy references through chi256. Target quartet signals
still change by order one between chi128 and 256, and centred enlarged
matrices do not certify the neutral-rank assumption. The conditional
L256/384 expansion was not launched because these checks failed. Recipes,
small data, source hashes and convergence limits are published (REPORT §9.219).

## 2026-11-25: proposed IAS numerical campaign

The [cluster plan](contrib/cluster_numerics_plan_20261125/README.md) prioritizes
converged quartet measurements and operator separation on the simple d=2
chain, then bulk modes and velocities. A smaller original-d=10 contact
response campaign targets the missing mobile-sector bounds. It incorporates
the new pi-pair and direct-quartet data of §§9.216–9.217, includes CPU
pilots and resource gates, and records the live Typhon capacity check.
This is a proposal; no research jobs were submitted and no CFT verdict changed.

## 2026-11-24: the quartet correlator on the four-term chain

The k = 0 quartet correlator, measured directly on the stored open chains at δ = 3/16, h = 1.783 (L = 256 and 384), gives x4 ≈ 2.05 ± 0.2. That is one error bar above the vertex inference 1.84 and within one of marginal, with the L drift pointing toward irrelevant. The signal is 7 to 23 times weaker in the c = 1 control. At the phase-1.53 bond the quartet stays momentum-mismatched (period about 430 sites). The independent code gives c(128 → 256) = 1.83 in even parity, against TeNPy's 1.76, and 2.03 in odd parity (REPORT §9.217).

## 2026-11-24: three checks on the four-term chain

An independent DMRG code reproduces the c ≈ 2 open-chain states at δ = 3/16, h = 1.783 to L = 128. c(h) between L = 128 and 256 steps from 1 to about 2 between h = 1.778 and 1.780 and stays at 1.7 to 2.7 across the wedge. The pair correlator in the wedge has a q = π component that the c = 1 neighbour lacks, so the quartet is commensurate, with dimension about 1.84 if the pair is a vertex operator. That is the one result so far that argues against an asymptotic c = 2. Koo–Saleur on rings (ED to L = 24, puMPS to L = 64) passes single-chain calibrations but cannot resolve this chain or a known c = 2 ladder at reachable bond dimension (REPORT §9.216).

## Moved from STATUS.md on 2026-11-24

These sat at the top of STATUS.md and inside its constructions section. Their content is folded into the current STATUS.md.

**First CFT audit completed (2026-11-23):** The managed investigation of
the fixed delta=3/16,h=1.783 qubit Hamiltonian is published, including an
independent AI audit. The finite-scale entropy evidence remains near two;
the asymptotic CFT remains unidentified. Under a matched generic two-boson
operator dictionary, the quoted exponents make the quartet the only
relevant generic locking harmonic, even with mixing. That dictionary and
the target coupling are unmeasured; a different assignment reproduces the
same two exponents without relevant generic locking. See the
[audited findings](contrib/qubit_ir_cft_team_20261123/README.md) and
[prioritized missing measurements](contrib/qubit_ir_cft_team_20261123/TODO.md):
pair momentum and primary identity, independent bulk modes and velocities,
normalized response, compactification, and longer-scale stability.

**New field-diagram investigation (2026-11-18):** One new GPT-6 Astra
Max chat is active on the h-dependent phase diagram of
H=sum[(9/16)XY+(7/16)YX+ZZ]-h sum Z. The
[assignment](contrib/research_coordination_20261116/CHIRALITY_FIELD_DIAGRAM_20261118.md)
covers the full field range and emphasizes the proposed c=3/2 transition
and unresolved nearby c about 2 readings. This is a research deployment,
not a new phase result; long production remains stopped.

**Stability round completed (2026-11-18):** All four GPT-6 Astra Max
chats completed. The modified d=9 bond gains volume-independent local
bounds through fourth port order and exact nonzero-port ground-sector
selection on compatible rings. Qubit work computes a connected
finite-density quartet response, exposes a bare-versus-dressed momentum
discrepancy, and specifies the missing full response measurement. The
original d=10 mobile model gains a uniform theorem for the canonical
zero-momentum contact response at half occupancy. All-scale CFT matching
and the full mobile selector remain open; no new microscopic central
charge is established. See the
[results](contrib/research_coordination_20261116/STABILITY_RESULTS_20261118.md)
and [assignments](contrib/research_coordination_20261116/STABILITY_ROUND_20261118.md).

**Current research priority and completed round (2026-11-18):** Large c
at microscopic d=2 and unbounded c at fixed small d. All four GPT-6 Astra
Max chats completed their assignments. The strongest new result is an
arbitrary-n leading-band theorem for a modified markerless d=9 bond.
The d=10 mobile work certifies selected finite sector comparisons and an
exact charge-field improvement. Qubit work computes finite quartet mixing
and proves crystal preemption in the tested three-valley leading slice.
No new microscopic central charge is established. See the
[completed results](contrib/research_coordination_20261116/FOCUSED_RESULTS_20261118.md)
and [assignment record](contrib/research_coordination_20261116/FOCUSED_ROUND_20261118.md).
The earlier battery-saving stop on long qubit production remains in force.

**Priority set on 2026-11-17:** Minimize physical on-site dimension while
also tracking term counts, coefficient hierarchy and strength of evidence.
A collaborator's reported d=10 arbitrary-c example had not yet been
identified then; the publication below resolves that source search.
The known d=10 demonstrator and two-flavour toy did not prove that claim.
That round audited <=10-state mechanisms and transfer
to the existing eleven-state alphabet, before further d=20/22-specific
work. A finite n=11 or n=13 band certificate must not be promoted to an
all-n result. See the [source ledger and assignments](contrib/research_coordination_20261116/SMALLEST_D_FOLLOWUP_20261117.md).

**Earlier follow-up (2026-11-18, before publication below):** Live GitHub
issues, comments, both branches and targeted history searches had not
located the reported d=10 arbitrary-c model. Results gave a separate
single-rail nine-state two-flavour resonant seed and an
eleven-state all-n clock/zero-port-selector/simple-tree reduction; neither
establishes arbitrary-c physics. The next calculations test three flavours
in the nine-state seed and all-n loop splitting in the eleven-state model.
The qubit chat studies symmetry-allowed locking operators while production
remains stopped. [Audit and scope](contrib/research_coordination_20261116/GITHUB_D10_AUDIT_20261118.md).

**Located (2026-11-18):** The reported d=10 candidate family is
[contrib/markerless_d9_d10/](contrib/markerless_d9_d10/README.md), written
on 2026-11-12 and kept in a local checkout until today. Nine material
states without markers have predicted c=n with frozen cells; one
uncoloured vacancy gives predicted c=n+1 at d=10. Its status is that of
the d=11 and d=13 bonds: certified logical band data at the listed n,
conditional infrared step, and no all-n theorem for that original
parameter schedule. The newer modified all-n band proof and finite mobile
comparisons are distinguished above. Thermodynamic mobile selection and
the dressed-band J/t budget remain open. See REPORT for the referee outcome.

**That earlier round is now complete:** The tested single-rail nine-state three-flavour point
has the desired bands but a coupled leading RG instability. The eleven-state
loop had analytically separated pair sums for a new n<=4 family; its all-n
moment condition was left open then and is resolved by the new sign proof
above. The qubit analysis allows quartet and mixed
locking and corrects the drift covariance used in C180; C191's chiral
implementation agrees with the correction. No c value was established and
no DMRG was restarted. [Results and qualifications](contrib/research_coordination_20261116/ROUND5_RESULTS_20261118.md).

**Finite-density follow-up (2026-11-18):** The
[connected quartet calculation](contrib/qubit_detuned_quartet_20261118/README.md)
gives nonzero finite-ring response coefficients at the fixed asymmetric
point, but they are not yet a continuum coupling. The
[dressed-mode audit](contrib/qubit_finite_density_modes_20261118/README.md)
finds a finite-window carrier shift of opposite sign to the bare-band
estimate and proves that the usual leading parameter probes have
insufficient response rank. A normalized four-channel response, target
velocities and a controlled thermodynamic mismatch are still needed to
apply the new coupled locking-versus-detuning criterion. These results
do not validate the order-of-magnitude stability estimate in item 5.

## Moved from the README on 2026-11-24

**Qubit update (2026-11-23):** The earlier c=3/2 interpretation of the
simple chirality chain was withdrawn on November 19. Its proposed c
approximately two region now has both infinite-chain and open-chain
entropy evidence, with the cleanest new point at delta=3/16,h=1.783.
The latest correlator estimates support the two-valley interpretation
there, but do not settle long-distance locking or establish a microscopic
CFT. The older large-blockade and phase-1.53 candidates remain conditional.
The [current review](contrib/qubit_c2_status_20261123/README.md) compares
the evidence, convergence limits and coefficient simplicity, and
reproduces the central-window fits from the committed tables.

The subsequent [independently audited team investigation](contrib/qubit_ir_cft_team_20261123/README.md)
identifies missing operator assignments and conditional locking tests;
it does not identify the asymptotic CFT. The two reported exponents can
admit different stability conclusions under different dictionaries.
The [prioritized to-do list](contrib/qubit_ir_cft_team_20261123/TODO.md)
specifies the missing pair momenta and quadratures, bulk modes and
velocities, normalized response, compactification and locking amplitudes,
with minimum measurements and data/resource requirements. See REPORT
§9.215 for corrections to the earlier interpretation.

**Stability round completed (2026-11-18):** The modified d=9 family now
has finite-order local interaction bounds independent of chain length
and exact nonzero-port ground-sector selection on compatible rings.
Qubit work computes a connected finite-density quartet response and
finds that saved carrier shifts disagree in sign with bare-band estimates;
the continuum matching needed to settle c=2 remains missing. The original
d=10 mobile model gains a uniform bound on one half-occupancy response
channel, with full thermodynamic selection still open. All four GPT-6 Astra
Max chats completed. No new microscopic c is established and the
coefficient hierarchies are not improved. The
[results and remaining gaps](contrib/research_coordination_20261116/STABILITY_RESULTS_20261118.md)
also distinguish the collaborator's separate, simpler c=3/2 numerical
qubit candidate. Long production remains stopped.

**Focused round completed (2026-11-18):** A new moment-sign proof gives
an arbitrary-n leading quadratic band family at physical d=9, using a
modified biased clock and L1 readout. The original d=10 mobile model gains
integer-certified finite sector comparisons and an exact conserved-charge
field improvement. Qubit work computes finite interacting quartet mixing
and proves crystal preemption in the tested number-conserving three-valley
leading model. No new microscopic c or unbounded-c CFT is established, and
the small-d coefficient hierarchy remains severe. All four GPT-6 Astra Max
chats have completed; [results and scope](contrib/research_coordination_20261116/FOCUSED_RESULTS_20261118.md).

**Ten-state family located (2026-11-18):** The reported d=10 candidate
family is [contrib/markerless_d9_d10/](contrib/markerless_d9_d10/README.md),
dated 2026-11-12 and published today. It removes the marker letters of the
d=11 and d=13 bonds: the predictions are c=n on nine-state frozen cells
and c=n+1 after adding one uncoloured vacancy, at d=10. The legal sector
is exactly invariant, eliminating finite-K leakage. Logical band data
are certified at n=9,10,11,12,14,16,20, not for all n. The infrared step
remains conditional, and the corrected mobile bond still needs a
quantitative J/t budget and multi-cell sector checks. This is now the
priority fixed-d family. An AI referee report is in the folder.

**Earlier completed round (2026-11-18):** The separate single-rail nine-state three-flavour
bond has six certified simple Fermi roots, but its generated interactions
destabilize the tested three-mode Gaussian state in the coupled leading
RG flow. The eleven-state loop gives full pair-sum separation for a new
analytic n=1,...,4 family and an explicit remaining all-n nonvanishing
criterion, without adding states. The qubit audit permits quartet and
mixed locking, corrects C180's drift covariance, and identifies the
momentum-pi pair exponent as a useful future diagnostic. No microscopic
central charge or unbounded-c theorem follows. See the
[completed-round summary](contrib/research_coordination_20261116/ROUND5_RESULTS_20261118.md).

**Earlier source audit (2026-11-18, before publication above):** Direct
GitHub branch, issue, comment and history checks found no d=10 arbitrary-c
source then; that source search is now superseded.
New work supplies a literal nine-state two-flavour resonant seed with a
favorable leading RG flow, and transfers clock, zero-port selector and
simple-band arguments to eleven states for arbitrary finite n. The first
does not establish arbitrary flavours; the second retains exact Cooper
resonances in its tree and an open all-n loop-splitting problem. Neither
establishes a microscopic CFT or unbounded c. The new tasks address those
gaps, plus qubit mode-locking criteria without restarting DMRG. See the
[source check and follow-ups](contrib/research_coordination_20261116/GITHUB_D10_AUDIT_20261118.md).

**Smaller-d priority and source audit (2026-11-17, historical):** The
reported d=10 unbounded-c construction had not yet been located; the d=10
models identified then were one- or two-flavour demonstrations. The
markerless contribution above supersedes this source-search conclusion.
Existing smaller candidates include d=11 frozen and d=13 mobile bonds
with certified finite members, and a d=12 mobile proposal with additional
heuristic dynamics. These are distinct from the recent d=20/22 all-n
program. The new round prioritizes <=10-state mechanisms and transfer
to the smallest concrete alphabet while preserving all CFT assumptions.
See the [source ledger and active assignments](contrib/research_coordination_20261116/SMALLEST_D_FOLLOWUP_20261117.md).

**V=4 size-scaling follow-up (2026-11-17):** The
[bulk-phase and entropy study](contrib/v4_bulk_diagnosis_20261117/README.md)
reaches L=144 in both parities and reproduces the L=96 state independently.
The latest interrupted chi=320 entropy slope is 2.57 for L=96 to 144,
versus 2.82 for L=48 to 96; size/window drift and incomplete accuracy
checks prevent identifying a thermodynamic c. Density/bond and secondary
valley-channel diagnostics do not establish persistent bulk order.
The user requested a battery-saving stop; all jobs are stopped and
checkpoints are preserved.

**Mobile length-selection test (2026-11-17):** A
[tail-sensitive comparison](contrib/mobile_length_selection_20261117/README.md)
reduces legal vacuum length words to explicit scalar vacancy problems at
J/t<=1/80. For every length, the second-order clock correction favors
the intended word in the weak marker-changing test. The scalar marker
response does not cancel; uniform selection and retuning remain unresolved.
Bounded checks retain the frozen selector and need no new penalty or
smaller J/t. The full construction's coefficient hierarchy remains.

**Two-term qubit diagnostic (2026-11-17):** The
[line `2XY+gZZ`](contrib/two_term_qubit_phase_20261117/README.md)
has an exact obstruction to the standard boost third charge, including
all range-two repairs, and a controlled large-|g| bulk-gap exclusion
with a non-explicit threshold. Near the flat point, a slow hopping is
generated at first order; this is not the tuned cancellation line.
Sector-resolved rings through L=20 and an audit of existing L=128 data
favor c=1 at g=1/2,1; stronger-coupling controls favor density order.
No all-g central-charge bound or new counterexample is established.

**Simpler qubit candidates (2026-11-17):** A
[46-run calibrated campaign](contrib/simple_qubit_candidates_20261117/README.md)
closes the missing local chi check for the old V=4 point at L=96.
Its common-basis form `(9/16)XY+(7/16)YX+ZZ-(7/4)Z` has four
monomials and coefficient spread 4 (six monomials and spread 28 in
the original basis). It is the simplest retained follow-up lead;
strong density modulation and unresolved size scaling prevent a CFT
claim. V=8 reaches L=128,chi=256 but still fails the chi-step gate;
small parameter probes show substantial density/sector changes.
No robust c>1 phase or new counterexample is established.

**Mobile vacuum-clock control (2026-11-17):** A
[coherent-gradient comparison](contrib/mobile_vacuum_clock_20261117/README.md)
proves a positive compressed clock-pin cost and bounds vacuum-clock
excitation weight with the terminal selector and vacancy dynamics retained.
Its sufficient J/t<=1/80 allowance is independent of the charged mass D
and cell length, in the stated tilted ensemble and its canonical
minimizing blocks. A parameter audit distinguishes genuine simplifications
from proof-induced hierarchies. Dressed dynamical matching, wrong-length
and illegal-sector selection, and the CFT remain open.

**Minimal qubit terms (2026-11-17):** The
[four-face classification](contrib/qubit_minimal_terms_20261117/README.md)
of `a(XX-YY)+b(XY-YX)+cZZ+hZ` excludes central charge above one when
pairing or interaction is absent, using the XXZ and free classifications.
The staggered-field and zero-field interacting faces retain explicit
unresolved regions. The latter is an asymmetric Ashkin–Teller model,
with a controlled C=1 neighbourhood of its XXZ limits. A common rotation
reduces six Pauli monomials to four but leaves all four independent
couplings; it cannot remove the reference candidate's invariant hierarchy.
The two-term subfamily `2a XY+cZZ` is a simple residual test, not a newly
established counterexample.

**First d=22 mobile auxiliary estimate (2026-11-16):** The
[mobile matching contribution](contrib/small_d_mobile_matching_20261116/README.md)
derives the literal contact-weighted representation and proves a positive
charged-rail pin cost with vacancy dynamics retained, in a positive
length-tilt ensemble and its canonical minimizing blocks. It also bounds
charged admixture at nonzero port and handles physical cyclic gluing with
one vanishing global energy allowance. Vacuum-clock matching, arbitrary
prescribed densities, wrong-length selection, and the interacting CFT
remain open; a separate canonical scalar-impurity lemma is not full matching.

**Exact qubit resonance hierarchy (2026-11-16):** The
[all-period parent analysis](contrib/qubit_resonance_hierarchy_20261116/README.md)
constructs exact nearest-neighbour qubit parents for every resonance
period m. On compatible rings their ground space has dimension L+1,
its singular limit is a span of single-residue Dicke multiplets, and
their gap has an explicit O(L^-2) upper bound. Exact local calculations
and larger complete-space checks find eighth-order motion at m=5,6.
These exact parents do not supply m positive-velocity conformal modes;
the general detuned phase problem and uniform local bound remain open.

**Resonant qubit detunings (2026-11-16):** The
[many-body and scattering analysis](contrib/qubit_resonant_liquids_20261116/README.md)
shows that the exceptional leading models sit at ferromagnetic density
thresholds. Their natural pair-amplitude detuning also creates particles
and retains a positive parent structure; treating it as repulsion alone
is incorrect. A separate hopping detuning mixes residue sectors and
passes the stated few-particle tests. An explicit fixed microscopic test
point is supplied, but its interacting infrared phase remains unverified.

**Coordinated follow-up (2026-11-16):** An
[independent effective-model check](contrib/research_coordination_20261116/README.md)
shows that the new three-/four-valley qubit branches, at their specified
sixth-order threshold, are positive configuration-graph Laplacians with
ferromagnetic single-residue sectors and exactly L+1 ground states on
compatible rings. Their band minima alone do not supply three or four
conformal modes. Follow-up work studies admissible detunings, the general
resonance hierarchy, and mobile matching for the d=22 family. The original
large-chi qubit convergence test remains blocked on production resources.

**Qubit cancellation classification (2026-11-16):** The
[new perturbative classification](contrib/qubit_cancellation_classification_20261116/README.md)
identifies both dilute and dense classical cancellation branches, gives
their complete fourth-order operators, and finds a sixth-order obstruction
to scalar cancellation on the dense branch. Two exceptional dilute paths
produce distance-four and distance-three hopping; the earlier parent paths
instead extend the blockade through distance eight. Exact symbolic and
full-sector finite-ring checks are supplied. Neither a two-valley argument
nor parent tangency proves a finite bound on total interacting c; universal
local boundedness remains open.

**Frozen d=20 defect stability (2026-11-16):** An
[exact cutting comparison](contrib/small_d_defect_stability_20261116/README.md)
now selects the all-length-n ground sectors at strictly nonzero port
coupling on rings divisible by n+1. It gives a positive cost per wrong
cell and per forbidden bond, uniformly in volume and wrong-cell length,
with finite grammar penalty and the required positive readout. No
chemical-potential retuning is needed. The interacting CFT identification,
incompatible-ring qualification, and d=22 mobile matching and defect
questions remain; this is not an unbounded-c counterexample.

**Smaller fixed-d candidate (2026-11-16):** The
[new 22-state mobile family](contrib/smaller_d_unbounded_20261116/README.md)
has an explicit bond, an exact all-length cell selector and an arbitrary-n
leading-band argument, with proposed c=n+1. Its frozen precursor has d=20.
The infrared conclusion remains conditional on mobile ground-sector stability,
vacancy matching and multichannel conformal control; it has not had
independent review. The note distinguishes this unbounded-c target from
the smaller finite-c candidates and records the
[compactness argument and its missing hypothesis](contrib/smaller_d_unbounded_20261116/COMPACTNESS.md).

**Small-d continuation (2026-11-16):** The
[stacking and vacancy note](contrib/small_d_lifting_20261116/README.md)
proposes attainable c=2,3,4 at d=2,3,4 while leaving their maximal values
open. Two onsite copies give d=4, c=4 exactly if the qubit c=2 seed is
confirmed. An explicit d=3 vacancy lift targets c=3, with additional
Gaussian stability and finite-coupling matching hypotheses. Exact closure
proofs, an entropy identity, and finite-matrix checks are supplied; no new
thermodynamic central charge is measured.

**Proposed revised qubit conjecture (2026-11-16):** For a fixed Hermitian
nearest-neighbour qubit bond repeated with **one-site translation symmetry**,
the [new working conjecture](contrib/d2_updated_conjecture_20261116/README.md)
is total unitary conformal central charge c≤2, conjecturally sharp but now
explicitly assessed as a tentative upper-bound guess. This is
not a proved upper bound or a promotion of the numerical c≈2 candidate to
an established counterexample. The note gives the exact microscopic-U(1)
reduction to c≤1, checks the two-valley mechanism, and tests repeated
blockade tuning, including two exact nonconformal frustration-free families.
Additional composite or neutral critical sectors remain the principal gap
in a general argument.

**Independent continuation (2026-11-09):** [new checked contributions](contrib/counterexample_push_20261109/README.md)
give an exact binding boundary and pair wavefunction for the Fibonacci
qubit candidate, identify its leading omitted number-changing term, and
improve the d=13 legal projected pin bound from J/4096 to J/135.
The qubit result agrees with C175's new two-body obstruction; its
finite-density c remains open. The [route audit](contrib/route_audit_20261109/README.md)
ranks d=13 as the strongest mature construction and keeps its
model-specific matching and relative defect hypotheses explicit.
The same continuation supplies a [new transverse-DM qubit family](contrib/counterexample_push_20261109/FACILITATED_ROUTE.md)
whose complete effective Hamiltonian weakens binding perturbatively;
the apparent small-ring crossing is strongly size dependent and is not
a counterexample claim.

**d=2 update (2026-11-10):** More accurate full-spin reruns recover c≈2
at the phase-1.53 point through L=256. The earlier unconverged L=128
downturn does not reproduce. Six tuned bonds give ground-branch entropy
estimates 1.94–2.03 from 128 to 256 sites, with calibrated controls.
The L=256 entropy still changes too much with bond dimension, so no
registered pass or established d=2 counterexample is declared. L=512
runs are recorded as in progress; infinite-chain microscopic convergence
remains open. See [current status](STATUS.md) and the [ground-sector
selection audit](contrib/d2_status_audit_20261110/README.md). The transverse-DM
points previously tested read near c=1.

**Conditional large-d constructions (scope clarified 2026-11-17).** Explicit
chains predict c=14 at d=13 and unbounded c at fixed d=4464, subject to
their stated matching, sector-selection and infrared inputs. The finite
certificates do not by themselves establish those microscopic CFTs.
The proposed replacement, Σ_a c_a v_a ≤ π M log₂ d, survives the recorded
tests and is proved in the stated classes, but remains open in general.
See [STATUS.md](STATUS.md) and each construction's hypothesis ledger.

A d=24 conditional counterexample candidate is recorded with independent AI reviews and a [fresh adversarial audit](contrib/counterexample_audit_20261028/README.md). The earlier verified-counterexample wording is withdrawn: finite-J matching and a uniform dressed-defect comparison remain open. The working standard is theoretical physics (standard RG, controlled perturbation theory, calibrated numerics), not mathematical rigor.

- **Small-alphabet candidates with finite certificates (2026-10-29): d = 11 frozen with predicted c = 11, and d = 13 mobile with predicted c = 14.** Explicit route-A bonds with certified finite members, refereed, and red-teamed for d = 13; both rest on the same inherited infrared inputs as the d = 24 candidate. Full bonds and status in [contrib/small_d_note/](contrib/small_d_note/note.pdf) and STATUS.md. The logical vacancy model gives calibrated c = 2, 2.9 ± 0.1 and 3.98 ± 0.05 at n = 1, 2, 3 (REPORT §9.34, §9.55, §9.67). The smaller d=12 mobile proposal is separately recorded with additional heuristic dynamics.

- **Unbounded c at fixed d0 = 4464 (the C39/C44/C45 wrapper).** c = n + 1 for every n, conditional on the Wilsonian input S. Several pieces of S are now proved and refereed (massive matching C48, ensemble transfer C58, c from a Gaussian limit C51); the open core is the constructive RG (Lemma N and lemma TP). The full microscopic demonstrator flows to its matched XXZ Luttinger liquid numerically (REPORT §9.58). Expert summary: [contrib/expert_note/note.pdf](contrib/expert_note/note.pdf).

- **d = 2.** No c > 1 found in about 103,000 sampled qubit chains of the residual strata, on the staggered branch to L = 256, or inside floating phases (REPORT §9.37, §9.40, §9.62); the analytic covering argument is not complete.

- **d=24, predicted c=24: a one-vacancy candidate.** Add one mobile vacancy to the explicit 23-state chain, with its original bond acting on occupied pairs. The local phase-model representation, certified 23-band reference, nonzero-coupling sector bounds and physical momentum rules support 23 payload bosons plus one charge boson, conditional on finite-coupling matching and defect stability. Published local perturbation bounds control the original cell machinery. The conclusion uses conventional Gaussian phase stability; no microscopic c=24 measurement or rigorous CFT-limit theorem is claimed. Read [the construction and independent reviews](contrib/counterexample_campaign/COUNTEREXAMPLE_D24.md).

- **Independent vacancy continuation.** A proved density window removes exact half-filling tuning from the proposed d=24 construction. New reviews check the local perturbation argument and C39's all-n finite input, including a new exact four-mode certificate. A full microscopic d=3 control has entropy and independently calibrated energy scaling consistent with c=2; this tests the vacancy mechanism, not the c=24 chain. See [the proofs, reviews and numerical data](contrib/vacancy_continuation/README.md).

- **Small d: no counterexample.** Nothing above d − 1 at d = 2, in symmetric families at d = 3 to 7, or at the best d = 4 target. The d = 3 hint failed its own follow-up (C12); an independent check remains pending in the recorded status.
- **New d = 2 proof reductions.** Arbitrary uniform fields in the symmetric ferromagnetic rank-one class give at most c = 1/2, using a recent rigorous gap theorem and the exact Ising solution. An exhaustive classification of additive on-site spin charges leaves one additional two-parameter staggered-field family; exact gap arguments exclude both outer regions. The full qubit conjecture remains open. See [the proofs and remaining region](contrib/d2_gap_reduction/README.md).
- **No general proof.** Every lattice quantity we know that bounds c grows like (a length scale) × log d. Proofs exist for quasi-free chains (c ≤ log₂ d), SU(d)-symmetric bonds, and some classes of IR theories, and there are conditional bounds.
- **Large d: a candidate physics-level refutation.** The new sparse species-graph family has predicted c=(p+1)(p²+p+1)+1 and microscopic d=O(p² log p), so c/d diverges. Exact finite constructions now supply the ports, reversible circuit, O(q log q) controller and initialized positive core; the existing mobile wrapper applies. The conformal conclusion uses stated standard massive-sector integration and Gaussian RG inputs. It is not a rigorous thermodynamic theorem or a measured numerical violation. Read [the complete candidate argument](contrib/research_continuation/PROPOSED_COUNTEREXAMPLE.md) and [the infrared audit](contrib/research_continuation/IR_AUDIT.md).
- **Unbounded c at one fixed d remains conditional.** C39/C42 and the C44 wrapper now supply a finite spatial construction at d₀=4464. C45 gives a coupling schedule conditional on a stated Wilsonian input S; C46 proves partial rigorous results but leaves the full infrared step open. Read [the referee](contrib/referee_C44_C45/README.md) and [C46](codex/work_C46/RESULT.md). The sparse first-order family with growing d is a separate route.

[STATUS.md](STATUS.md) has the list of where help is most useful, and [STATUS_DETAIL.md](STATUS_DETAIL.md) the details.

The [direct-attack continuation](contrib/direct_attack_20261028/README.md) supplies ultraviolet matching bounds, an exact exclusion of a hidden free-fermion qubit mechanism, and an independently AI-audited thermal massive-matching theorem allowing infinite excited cell spaces. The retarded multichannel RG and central-charge conclusion remain open.

The [physical-ensemble continuation](contrib/thermal_ensemble_20261028/README.md)
proves interacting physical-to-rooted pressure transfer, an all-length
pressure-zero theorem and a length-tilted thermal reference comparison.
Its [positive completion and matching application](contrib/thermal_ensemble_20261028/MOBILE_MATCHING_APPLICATION.md)
repair the mobile bond on illegal words, retain d0=4464 and the complete
legal dynamics, and supply the full-space massive and ensemble inputs.
The parallel [frozen-chain continuation](contrib/decisive_attack_20261028/README.md)
controls the frozen-defect pressure while retaining the incompatible-ring
qualification. The logical infrared conclusion remains open in both.

**Reversible digit compiler (2026-10-28):**
[digit_compiler](contrib/digit_compiler/README.md) gives fixed tables for all
generator arithmetic and selected-array operations, then compiles them to
one physical reversible head. Actual arithmetic runs restore every work and
history cell. Full-space local permutation gates also pass autonomous
compute/reset cycles. Whole-interpreter storage and dispatch, initialized
Hamiltonian composition, and the final violating dimension remain open.

**Digit compilation and infrared progress (2026-10-28):**
[digit_compilation](contrib/digit_compilation/README.md) supplies an explicit
96-entry parameter-reader table, eleven finite local arithmetic kernels,
and checked execution of eight arithmetic opcodes inside the complete
21-mode circuit generator. All 287,798 abstract gates match. A separate
matrix theorem gives the explicit Gaussian stability budget delta<5/13,
including density-current couplings and unequal velocities. The remaining
memory/controller composition and microscopic low-energy reduction are
still required; no new violating dimension or central-charge measurement
is claimed.

**Microscopic implementation progress (2026-10-28):**
[executable circuit and controller work](contrib/controller_instantiation/README.md)
now supplies a full sparse-encoding gate generator, explicit reversible
dispatcher and length-counter tables, a repaired input-format check, and
a saved d=240 one-mode test Hamiltonian. The autonomous program generator,
verified program initialization and endpoint readout still need to be
composed into the high-channel core. The saved fixture is not a c-d violation.

The [autonomous-controller continuation](contrib/autonomous_controller/README.md)
now composes blank program generation, coherent execution, endpoint readout
and complete reset in one explicit local machine for a demonstration program.
Its initialized clock is also instantiated. A separate fixed 3,115-instruction
word program reproduces the full sparse-circuit generator; digit-level local
compilation and high-channel composition remain. Two explicit parameter-query
gates remove the need to decode the chosen prime from cell length. None of
these demonstration dimensions is a newly claimed violating d.

Additional derivations from the chat "Prove c d conjecture" are collected in
[contrib/chat_followup/](contrib/chat_followup/README.md): a species-torus
selection rule for the encoded target, a massive-auxiliary construction,
exact extensions of controlled classes, and a detailed qubit catalog. The
imported proposal remains conditional; the [new continuation](contrib/research_continuation/README.md) gives a different sparse-graph construction. Also see [C14's progress
log](codex/work_C14/PROGRESS.md) for its reported physics-level counterexample
to the proposed velocity-weighted Casimir bound; that does not refute c-d.
