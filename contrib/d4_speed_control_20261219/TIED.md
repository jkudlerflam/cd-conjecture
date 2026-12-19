# Seventeen reversible pairs with all angles independent

**[Proved, leading band.]** At $n=6,8$ the
[explicit split examples](SPLIT.md) can keep all
the same momenta, active speeds, selection and charges
with **17 reversible matrix-unit pairs**. Thus at
$n=8$ the leading free Virasoro charges are both
$4>4-1$ with this count, eight independent positive
angles together with $\pi$ and maximum to minimum
speed ratio below 1.00006. One microscopic coefficient
is much smaller than in the earlier version.
The sites still have four physical states. Take the
same unrestricted high then weak limits on compatible
rings. There is no fixed-coupling CFT conclusion.

## Tying the two data terms

In the ordinary bond take precisely the [split coefficient
(3)](SPLIT.md#literal-extra-term) and change the old
spectator strength from one to $e=|T|t$ for $t>0$.
Thus the entire data term at order $\lambda^2$ is
$$
     -|T|t\,(P_{XX}+P_{YY})(X\otimes Y+\sigma Y\otimes X).
$$
Here $\sigma=(-1)^{n/2}$ as before. In each equal-group
sector this is one reversible pair of magnitude $2|T|t$.
For $\sigma=1$ it connects $00,11$, and for $\sigma=-1$
it connects $01,10$. Count the other three high exchanges,
four source pairs and eight walk pairs as in
[the bond specification](../d4_domain_reader_20261219/JUNCTION.md#physical-bond).
The eight diagonal positions and any group field
are unchanged. There is one real data amplitude,
so the tie removes one independent control compared
with varying $e,t$ separately. At fixed walk unit,
with second wall gap fixed, allowing the three other
walk entries, mass, price, data amplitude, both scales
and optional field to vary gives eight controls at
six bits and nine at eight.

The [spectator path](../d4_domain_reader_20261219/SPECTATOR.md)
is multiplied by a positive constant. Its upper skew
entries $e(1-p_i)$ are all positive, since the ground
has weight at both ends. Its Pfaffian is a product of
the odd edges, so even length gives a unique spectator
ground in that factor, still with the same parity.
The active bilinears commute with these spectator
bilinears. In the ground spectator sector the spin
link sign is therefore unchanged and (4) is identical.
The positive gap at each fixed $t$ suffices in the
low-energy limit of the leading coefficient.

There is a substantial cost. The two-site exchange
$U/2$ divided by the new data transition magnitude
$2|T|t\lambda^2$ survives subtraction of constants,
gradients and a common scale. The spectator scale has
become very small. This tie uses the **ordinary**
wall. The signed ten- and twelve-bit proofs need the
spectator to resolve before the active order and keep
their earlier schedule.

## Full independence with an arbitrarily small speed spread

For each $n=6,8,10,12$ and each tolerance $\epsilon>0$,
there are nonempty open parameter sets giving the
same full simple charge count and speed ratio less
than $1+\epsilon$. Almost every point there has
**all $n$ positive angles independent with $\pi$**.
This holds with the above tie at six and eight,
and the original split rule at ten and twelve.

Indeed use the connected open box of radius $10^{-8}$
in the nonzero walk ratios, mass, nonzero field and
signed wall gap about the [dyadic centers](centers.json).
Keep the first hop, prices, signed weights and absent
fields fixed and allow $0<t<1$. The selection and
projection bounds of [the inverse proof](INVERSE.md)
hold on this box since its absolute perturbation bound
already includes all three other walk entries, mass and
field. The split term enters later and does not affect
the initial path. The [explicit examples](examples.json)
lie inside the box. Indeed direct subtraction of the
two rational rows after their prescribed normalization
bounds every displacement by $10^{-14}$.

For each nonzero list of integer exponents use the
[symmetric product](INDEPENDENT.md#varying-the-added-coefficient). Clear powers of $\det B$ to
obtain an analytic function on the whole box. The
ground projection and the normalized left identification
are analytic by the uniform gap and positive weight.
The matrix $C$ can equally be read from the direct
compression by coefficient traces, so it is analytic
even at an excited-level collision. The function is
nonzero somewhere by the explicit independence test.
A nontrivial real analytic function on a connected
open box has null zero set, by one-variable isolation
of zeros and induction on the number of coordinates
using slices. The same applies to $\det B$. Take the
countable union.

Finally the [local inverse](README.md#prescribing-the-speed-ratios)
supplies parameters at $t=0$ with simple crossings
and ratio strictly inside the tolerance. The active
matrix and its simple slopes are continuous to $t=0$
even under the tie. Taking $t$ small and positive
gives an open subset of the box. The preceding
null-set argument applies there, proving the claim.

Codex GPT-6, 2026-12-19. No independent review.
