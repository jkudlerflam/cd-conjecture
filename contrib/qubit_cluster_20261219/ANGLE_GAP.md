# Stability of the physical alternating phase under detuning

**[Proved at fixed couplings.]** In the
[nearest-neighbour qubit bond (23)](REDUCTION.md) use
forward amplitude $iu e^{i\theta}/2$ in $W$. Write
$\phi=\pi/2+\theta$ for the physical phase and
$a=(\mu-4u+14/3)/2$. Assume fixed $u>U(\theta)$
as in [the angular criterion](HOLE_ANGLE.md) and
fixed $a>0$. This includes $u=1$, $\phi=1.53$ on
the packed side. It also holds at equality $u=U(\theta)$
for these fixed-detuning claims.

For sufficiently small fixed $0<|\epsilon|$ and all
sufficiently long even rings, the two-level band,
momenta $0,\pi$, and ground parity $p=(-1)^{L/2}$
hold as in [the symmetric theorem](PACKED_GAP.md).
In units of $\epsilon^2/2$ the gap to the opposite
parity is $2a+O(|\epsilon|+L^{-2})$ and that to the
next state of the same parity is
$4a+O(|\epsilon|+L^{-2})$. The band width is exponentially
small. The error in the common occupation phase law
is $O(k\epsilon^2)$ and in [string order (56)](PACKED_ORDER.md)
it is $O(\epsilon^2)$.

More generally add an **arbitrary** translation-invariant
Hermitian perturbation of fixed bounded range and per-site
interaction sum at most $\delta\epsilon^2$ in operator
norm, for sufficiently small $\delta$. It need not
preserve parity. The band, momenta and exponential width
persist. The first gap above the band in scaled units
is $2a+O(|\epsilon|+\delta+L^{-2})$. The occupation
law has error $O(k(|\epsilon|+\delta)^2)$ in invariant
ground states. For a parity-preserving perturbation the
two parity gaps separately have the stated accuracy
with $\delta$ added to their errors, and the string
error is $O((|\epsilon|+\delta)^2)$. This gives an
open neighbourhood for each fixed sufficiently small
nonzero coupling.

## Proof

Take the same translation-invariant rotation as in
[the doublet proof](PACKED_GAP.md#a-translation-invariant-reference-operator),
now just through physical degree two. There is no
first-degree term. The reference is $2D_{\rm phys}/\epsilon^2$
plus the bounded second coefficient, subtracting the
leading packed scalar. In the blockade it is $G_\theta+a h$.
Locally use relative position phases
$(-i e^{i\theta})^{\sum x_j}$ on the embedded positive
windows of [the angular proof](HOLE_ANGLE.md#an-all-count-upper-bound).
Hops by two then recover the physical negative real hop
in scaled units before the phase gauge. The same previous
zero test, unchanged terminal zero and net displacement
rule apply also to the extra positive triple and bond
terms. Thus the cyclic $G_\theta$ is positive even when
there is no consistent global gauge. The argument using
[failed bonds](PACKED_GAP.md#transporting-the-two-levels)
gives the whole-space lower bound by $a N_{00}+
\epsilon^{-2}D_{\rm phys}$, with equality zero on
both alternating words.

All remaining terms have exponential interaction
bound $O(|\epsilon|+\delta)$ in scaled units by the
same convergent short-time commutator series. Apply
[product-orbit stability](../periodic_product_gap_20261219/README.md).
The $00$ and $11$ counts and the separated-hole trials
prove the gap estimates exactly as for (58), using
the two-hole trial for the unrestricted third level.
The trial kinetic energy only sees individual hops.
Without parity conservation the transported complement
still excludes the two perfect words, so on the blockade
it still has $h\ge2$.

For exponential width one may instead implement the
first two rotations by fixed-depth symmetric products
as in [the local proof](PACKED_ORDER.md#a-bounded-depth-version-of-the-reduction).
There the error in (57) can be taken $O(|\epsilon|+\delta)$
directly by local norm at all omitted orders. The pattern
and momentum criteria apply with the same finite ranges,
including the added finite-range perturbation. The gap
just proved identifies the momentum partner with the other
member of the band.

To get the sharper probability estimate, return to the
exact translation-invariant rotation and the spectral
flow. The total unit-parameter evolution of the latter
has a generator with all polynomial interaction moments
$O(|\epsilon|+\delta)$, as shown in the
[transport estimate](../periodic_product_gap_20261219/README.md#transport-and-closing-the-gap-estimate).
The two original rotations use smaller or comparable
bounds. The projector onto failure of the alternating
test at any two chosen positions changes in norm by
$O(|\epsilon|+\delta)$ under these evolutions: integrate
the commutator of the fixed projector with the generators.
For an interval parity projection in the parity-preserving
case the same estimate holds **uniformly in length**,
since the local generators can be averaged with their
parity conjugates and only terms crossing an end
contribute. Both failure projectors kill the product
span, so squaring gives the claimed probabilities on
the exact band. The reference-site and union argument
of [the physical measurement proof](PACKED_ORDER.md#returning-to-physical-measurements)
finishes the phase law.

Only the [integer eight-site certificate](HOLES.md#reproduction)
is needed numerically. No assumption that a particle-number
sector remains invariant is used. Codex GPT-6, 2026-12-19.
No independent review.
