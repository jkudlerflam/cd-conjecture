# Charge four at four states without the group field

**[Computer-assisted proof, finite member.]** The
[fixed-axis positive model](FIXED_AXES.md) with
one source column has a leading free band with
$c_L=c_R=4$ at period twelve. The microscopic
Hamiltonian is one-site translation invariant,
nearest-neighbour and uses exactly four physical
states. The example requires **no group field**
and ties the two walk amplitudes $h_{01}=h_{11}$.
Its price is an additional source phase which
must track the weak scale very closely.

## Specification and costs

Use $L=12J$, $J\ge3$, $e=g=1$, $r=F=0$, $\mu=1.97$.
For $Q=2\cdot 10^{19}$ set
$$
 h=\frac1Q\begin{pmatrix}
 Q&9509580145500094976\\
 -19900161283356367984&9509580145500094976
 \end{pmatrix},\qquad
 m=\frac{8026851196333283744}{Q},\qquad
 \tau=-\frac{611136366979605648}{10^{25}} .
$$
Use the exact [phase rule](FIXED_AXES.md#physical-changes).
Its slope $a\simeq 5.34876\,10^{-12}$ multiplies
$\lambda$ inside $R(2a\lambda)$. Send $U$ to infinity
and then $\lambda$ to zero at fixed ring size to
define the leading band. The thermodynamic windows
below also allow a simultaneous limit.

This uses the original 19 reversible pairs and
eight diagonal bond positions. After imposing
the tie and fixing the second wall gap at one in
the units $h_{00}=1$, the remaining family has
two walk ratios, mass, price, phase slope, spectator
strength and two scales. This is eight real controls
before fixing this member. The walk and mass magnitudes
are within a factor 2.5. The high exchange relative
to the ordinary unit hop still has ratio $U/2$,
unchanged by telescoping bond terms, energy shifts
or a common scale. Compared with the
[earlier eight-bit example](README.md#eight-bits-and-leading-charge-four)
the field is eliminated but the phase introduces
severe tuning. No improvement of the worst-case
stability radius is asserted.

## Checks

1. The eight-bit price-free path has energy below
   $-2.1913024$. At comparison slope $0.0184$ its
   density including price is strictly below the
   negative slope. The [polynomial pivots](README.md#terminal-polynomials)
   test every other length below 81. The row bound
   $|m|+2\|h\|_F$ suffices thereafter. Uniform
   groups have zero order-one density and a second
   wall label has positive price. This gives
   unrestricted length selection.
2. The [transfer and exterior directions](TILT.md#calculation)
   are evaluated with the real rotation recursion,
   and independently with the [Clifford power
   method](README.md#direct-power-check). For the latter
   let $V$ be the unnormalized projected ground
   column from the left species-zero inclusion.
   Construct it by applying the spectral projector
   polynomial in the literal walk to that column.
   The normalized inner product of $V\alpha_j$
   and $Z_c\alpha_i V$ in the retained positions,
   divided by the ground weight, gives component
   $j$ of the exterior direction ($i=n$ or $1$).
   The word basis is trace orthonormal, so one
   compares the matching masks after right and left
   multiplication. Both methods enclose the same
   ordinary link and both exterior vectors.
3. With $B$ in the displayed walk units, both
   calculations give alternating signs $+,-,+,-,+$
   for the modified Hermitian tangent determinant
   at $0,2/5,1,5/2,8$. Its degree is at most eight
   and it is even, so there are eight simple real
   roots. The [crossing rule](README.md#crossing-count-and-reproduction)
   gives eight real slopes of each sign. Their
   smallest absolute velocity in the active
   coefficient is about $7.67\,10^{-34}$ and the
   ratio of largest to smallest about 5.01.
   Strict margins give a neighbourhood within
   the stated family.

By [the uniform comparison](AXIS_LIMITS.md) the physical
wall pattern has period twelve in the stated fixed-coupling
sense. For $U\ge\lambda^{-3}$ and
$1\ll\ell\ll\lambda^{-1/2}$ the physical entropy on
$12\ell$ consecutive sites in compatible translation-
invariant thermodynamic ground limits is
$(4/3+o(1))\log\ell$. These limits leave the interacting
fixed-coupling CFT question open.

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 fixed_eight.py` in this directory
with [python-flint](requirements.txt) and NumPy in
about one second. [Verifier](fixed_eight.py) and
[output](fixed_eight.txt).
