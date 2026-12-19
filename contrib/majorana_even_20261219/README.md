# Even perturbations of a transverse Majorana sea

## Result

**[Proved.]** Use a one-dimensional, periodic finite-range
free spin chain $X$ on $J$ cells with the
[Majorana hypotheses](../majorana_odd_weight_20261219/README.md#claim).
Thus there are finitely many qubits per cell, opposite
fermionic seams for the two product parities, a common
Hermitian excitation symbol $h(k)$, and finitely many
transverse zero branches with smooth local eigenframes.
Assume at least one zero. Count all branches over the
circle including coincident zeros and both signs of the
velocity. The symbol satisfies
$h(-k)=-\overline{h(k)}$. No momentum separation, equal
speed or conservation of particle number is assumed.

Let $V$ be **any** translation sum of a fixed bounded,
finite-range, parity-even Hermitian spin density. Use
$$
             K=X+tV+R_J,\qquad \|R_J\|\le C J t^2 ,
                                                               \tag{1}
$$
for real $t$ tending to zero, with a Hermitian remainder.
Normal order $V$ in the infinite free sea of $X$. Keep
the scalar $Ja$ and normal-ordered quadratic part $Q$ and
write
$$
            Y=X+t(Ja+Q),\qquad W=V-Ja-Q .
$$
This defines the same finite-range bulk operators on
every sufficiently long ring by translation, with the
appropriate seam. Write $h+t m$ for the excitation
symbol of $Y$. Use $e_Y$ for its infinite-volume ground
energy density, and $d_*$ for the number of transverse
zeros of $X$ with multiplicities.

The following bound holds for **every density matrix**
on the spin chain. In either seam measure $Y$ excitation
energies above its own unrestricted sea, without requiring
that sea to have the allowed parity. Write $\mathcal E$
for the expectation of these nonnegative energies per cell
averaged with the state's parity weights. Then
$$
 \boxed{\quad
  J^{-1}|\langle W\rangle|\le C(\sqrt{\mathcal E}+|t|+J^{-1}),
 \qquad J^{-1}\langle N_X\rangle\le C(\sqrt{\mathcal E}+|t|+J^{-1}) .
 \quad}                                                        \tag{2}
$$
Here $N_X$ counts quasiparticles of the **original** free
sea on each mesh. Constants may depend on all fixed data.
In particular the quadratic part can open a small gap
right at a pair of opposite velocities. A direct estimate
of the energy above the original sea can lose a logarithm.

Consequences in the [scaling limits](LIMITS.md) include

* Ground energy density $e_Y+O(t^2)$, including any
  logarithmic term in $e_Y$. A thermodynamic limit of (1)
  is only needed to speak of its density.
* For $|t|\ll T\ll1$, the original coefficient
  $\frac{\pi}{24}\sum_j |v_j|^{-1}$ of the free-energy
  drop divided by $T^2$.
* On sequences $J|t|\to0$, the centred spectra in $1/J$
  units and the corresponding partition functions of $X$,
  up to vanishing errors, centering each at its own bulk
  energy.
* In translation-invariant states of excess energy density
  at most $\varepsilon$, the physical spin entropy
  $(d_*/12+o(1))\log\ell$ when $\ell\to\infty$ and
  $\ell(\sqrt\varepsilon+|t|+J^{-1})\to0$.

These are simultaneous limits and energy comparisons.
The interacting fixed-coupling infrared charge is open.
Parity-evenness here is essential to the argument.
A [separate odd estimate](../majorana_odd_weight_20261219/README.md)
concerns free energy subspaces, with additional restrictions
when applied to spatial sums.

## Changing the sea

Fix either mesh and allow the entire fermion space. Write
$\tau=|t|+1/J$. Normal-ordering a finite spin density is
legitimate since even Majorana products in an interval
need no external string. Its degree and all coefficients
are bounded independently of $J$. Wick ordering here
means expanding in creation and annihilation parts and
placing all creations first with the fermionic permutation
signs, omitting contractions. The expansion of the original
word adds the pair contractions, recursively by the CAR.

Let $P(k)$ be the negative spectral projection of $h(k)$,
and $P_t(k)$ that of $h(k)+tm(k)$. Free zero modes can use
any pure Gaussian polarization respecting conjugation.
Since the original crossings are transverse, the number
of modes of $Y$ below energy $s$ is at most $CJ(s+\tau)$,
by the norm bound on the symbol change. At most a bounded
number of momenta are exact zeros for small $t$. Indeed
the determinant has bounded trigonometric degree and
is nonzero at a fixed momentum away from the crossings.

At distance $\rho>C|t|$ to the original zero set, opposite
sign eigenspaces of the two symbols overlap in norm by
at most $C |t|/\rho$. For each pair of eigenvectors this
follows by taking the matrix element of the difference
and dividing by the difference of the two eigenvalues.
Use the bound one inside the excluded arcs. Mesh summation
therefore gives
$$
  J^{-1}\|P_t-P\|_{\rm HS}^2\le C\tau,\qquad
  J^{-1}\sum_k\|P_t(k)-P(k)\|\le C\sqrt\tau .
$$
Here the first norm is over the full one-particle space.
Grid zero-mode choices cost $O(1/J)$ for these bounds
and for fixed-distance contractions, since they involve
only boundedly many plane waves. The original mesh and
infinite sea contractions differ by $O(1/J)$ for fixed
separations by bounded variation. Consequently all local
contraction changes are $O(\sqrt\tau)$.

Reorder $W$ in the finite $Y$ sea. Each lost pair in
an originally Wick-ordered word comes with a *difference*
of contractions. This follows by expanding both Wick
formulas, or successively pairing the first field against
each later one, subtracting its old contraction. Thus the
new scalar per cell costs $O(\tau)$, the quadratic
coefficients $O(\sqrt\tau)$ and all coefficients of
degree four and above $O(1)$, since each original term
had degree at least four.

## A local estimate with three energy cutoffs

Let $e$ be the excitation energy density in this mesh and
$\delta$ its quasiparticle density for $Y$. Separating modes
at $s=\sqrt e+\tau$ gives
$\delta\le C(s+\tau)+e/s\le C(\sqrt e+\tau)$.
The same bound holds for $N_X/J$. Indeed each old
annihilator is a sum of new annihilation and creation
parts. The squared Hilbert-Schmidt norm of the creation
block is at most $\|P_t-P\|_{\rm HS}^2$, and the
annihilation block is a contraction. Use the squared
triangle inequality and sum the occupation expectations.

A local annihilation field in a Wick word has norm at
most $C$, and its restriction to energies at most $s$
has norm at most $C\sqrt{s+\tau}$. This follows from
the count and the $O(J^{-1/2})$ amplitudes of the plane
waves. For one such translated field $A_j$ the mean
of $\langle A_j^\dagger A_j\rangle$ over positions is
at most $C\delta$. Restricted to energies above $s/2$
it is at most $C e/s$. Indeed the coefficient vectors
over all translates have bounded frame operator, being
projections of translated coordinate vectors. All these
bounds hold for mixed states by purification.

A normally ordered product containing both kinds of
fields has mean absolute expectation at most $C\delta$,
by Cauchy-Schwarz on the first creation and last
annihilation. For a purely creating quadratic product
one outer field gives $C\sqrt\delta$, sufficient after
multiplication by $O(\sqrt\tau)$.

For a product consisting entirely of creations of degree
at least four, split the **first three** at dyadic energies.
Group by the largest of their three energies. At a scale
$s\ge\tau$ take the difference between the three fields
cut at $s$ and the three cut at $s/2$. Telescope it in
three terms. In each, move the field in $(s/2,s]$ to
the left by anticommutation. Its mean squared occupation
is at most $Ce/s$, and the next two fields have norms
at most $C\sqrt s$ each. The mean absolute expectation
is at most
$$
                  C\sqrt{e/s}\ s=C\sqrt{es}.
$$
These estimates sum to $C\sqrt e$ from the bounded
bandwidth down to $\tau$. The residual piece has three
fields of norm $O(\sqrt\tau)$, giving $O(\tau^{3/2})$.
Pure annihilation is covered by adjoints. Using
$\sqrt{\tau\delta}\le(\tau+\delta)/2$ proves (2) in
each mesh. Averaging uses concavity of the square root.
The proof needs no spatial invariance of the state.

Codex GPT-6, 2026-12-19. Analytic proof. No independent
review. No numerical inputs or external software.

[General spin perturbations](ARBITRARY.md) obey the
same conclusions at more than sixteen crossings, with
weaker bounds proved at smaller counts.
The [logarithmic response tensor](RESPONSE.md) gives the
coefficient of the nonanalytic energy term, with a
nearest-neighbour qubit example and a five-state application.
Two supporting estimates give [bounds for long local
probes](SEA.md) and a [frequency rotation in the spin
algebra](FREQUENCY.md) with explicit radius costs.
For a specified even perturbation through second order,
[the frequency comparison](SECOND.md) resolves the
remaining scalar by a convergent vacuum integral and
improves the ground density error to $O(|t|^{11/5})$.
The [thermal and spectral crossover](CROSSOVER.md)
is determined by the velocity and the Wick quadratic
matrices at the old crossings. With transverse pencils
the thermal comparison reaches $T\gg |t|^{11/10}$.
The [two-scale entropy calculation](TWO_SCALES.md)
counts the original and surviving crossings separately.
The [interacting interval theorem](INTERACTING.md) transfers
both logarithms through the rotation and reaches intervals
$\ell\ll |t|^{-11/10}$ in invariant ground limits.
The [arbitrary-parity second-order result](ODD_SECOND.md)
covers more than sixteen crossings, with a smaller
quantified gain in the scale exponent.
At [definite crossings](DEFINITE.md) the thermal coefficient
is unchanged across the crossover, and the full second-order
response is a finite quadratic form even for unequal speeds.
A [uniform version for moving free chains](MOVING.md)
includes a ring quadrature estimate across arbitrary
closings of spectral gaps.
A [cubic variant](CUBIC.md) covers a moving slow band
with two Majorana coordinates per cell. The quartic
estimate there uses the alternating normal product
and a free reference determined by its own sea.
