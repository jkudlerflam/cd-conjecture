# Uniform local elimination of the two upper penalties

Use the **original** [five-state interaction (1)](README.md)
with (3). Work at fixed $t,z,M$ for this part. In particular
one may choose $z$ first and take $M$ large afterwards.
Upper bounds below use the maximum absolute row and column
sums per local centre. Supports, numbers of overlaps and
circuit depths have fixed bounds independent of all couplings
and of length. Constants in intermediate estimates may depend
on parameters already fixed. This construction does not use
the signed-projector variant.

## Statement

**[Proved.]** Given any $\delta>0$ one can take positive
$h,\epsilon,b$ sufficiently small and then $N,U$ sufficiently
large in that order so that a bounded-depth local unitary,
arbitrarily close to identity on each fixed support, leaves
the following on every sufficiently long ring.

* Retain $U D_1$ and $N D_2$ with a fixed fraction set aside
  as the local diagonal prices
  $U h$ per hard pair $AB,BW,WA$ and $N\min(\epsilon^2/4,b)$
  per secondary pair $AA,BB,BA$. The balances are positive,
  commute with [the detector](DETECTOR.md) and annihilate
  perfect windows.
* On regular neighbourhoods retain exactly (2) with the
  stated $z$. Its local rules are restricted at **both**
  endpoints to regular windows with a fixed buffer, away
  from which the extension can be chosen arbitrarily with
  bounded coefficients at fixed $t,z,M$.
* The other local forms can be bounded in entrywise absolute
  value on nonnegative vectors by an arbitrarily small fixed
  fraction of the neighbouring diagonal prices plus $\delta I$
  per centre. Bounds here and below are for quadratic forms.
  Each price belongs to only boundedly many such estimates.
  Thus these entries can also be grouped with positive local
  diagonal payments as in the [cost criterion](DETECTOR.md).
  This conclusion persists under subsequent bounded-depth
  circuits of bounded local size that preserve each high
  pair test and commute with $D_1,D_2$, with a fixed factor
  on the error and arbitrarily small fractions of the costs.

## Local operations

For a Hermitian transition of modulus $w$ between two
configurations, diagonal amounts $a,b'\ge0$ on the two
ends pay its absolute form when $ab'\ge w^2$. This is
the two-by-two positive matrix test. We apply it on fixed
windows, using a fixed larger buffer to include all nearby
tests. The local dimension is fixed so a constant factor
for all entries of a fixed window is harmless. One can
combine contributions before testing by anchoring at the
first changed letter, with the same anchor on the adjoint.
The diagonal returns below are grouped by their producing
local trigger. Another way to handle diagonal identities
on regular words is to use the graph of admissible windows.
It is strongly connected since bits can be inserted between
any two regular strings. A local difference with zero sum
on every regular ring telescopes by summing it along paths
to each vertex. This gives a bounded local gradient which
can be subtracted on the full ring after extension by zero.
The same argument works for identities on the smaller wall
and neutral languages, using a bounded extra buffer to
complete runs before inserting bits. In each application
identities on all long rings suffice by repeating cycles.

Use the [symmetric local circuit](../small_marker_order_20261219/ROTATIONS.md#conventions-on-local-entries)
for each sum of anti-Hermitian generators. Its first two
coefficients on any initial interaction are the commutator
and half the double commutator. Its exact local remainder
is bounded by a constant times the cube of the small
parameter times the local size of that interaction. This
follows by the finite causal cone and the exponential
series on each gate. Use proper colourings with spare
colours for cutting and rejoining.

## First circuit

Write $V_1$ for the forward emission $\sqrt M Y+J$ summed
over bonds, and $B_1=V_1+V_1^\dagger$. For each emission
on a regular input in a fixed neighbourhood, form the
column of $D_1^{-1}V_1$ on the hard space and call the
sum of the resulting maps $A_1$. Only the neighbourhood
is tested. The [connected graphs](GATES.md) suffice also
at positive $h$, with the original weights, since they
were enumerated before taking the singular limit. The
inverse never acts on a distant defect. Specifically the
changed hard component has at most four states and ends
on unchanged flanks without propagating beyond them.
Extend the map locally using enough clean input sites to
cover those flanks. On a globally regular input it is
the actual inverse column. All compressed identities below
hold on locally regular inputs with a larger buffer since
they extend to arbitrary long regular rings by bits.

Take generator $U^{-1/2}S_1$ with $S_1=A_1-A_1^\dagger$.
The retained terms from $UD_1+\sqrt U B_1$ are
$$
 UD_1+\sqrt U(B_1+[S_1,D_1])
                 +[S_1,B_1]+\tfrac12[S_1,[S_1,D_1]] .
$$
The coefficient of $\sqrt U$ has no entry with a regular
endpoint locally, by the inverse equation. Every remaining
entry there has a hard endpoint because both factors of any
commutator product include the action of $D_1$ at one end
and $B_1$ itself requires a hard endpoint. Thus the second
end has a hard or secondary defect. Against prices $Uh$
and $N\min(\epsilon^2/4,b)$ it costs arbitrarily small
fractions by taking $N$ large, then $U$ large. The order-one
terms restricted to regular endpoints give exactly
$-V_1^\dagger D_1^{-1}V_1$. Indeed the first commutator
contributes twice this return and half the second
commutator subtracts one copy. All tails including conjugation
of the lower interactions vanish locally as $U\to\infty$
at fixed other parameters.

## Second circuit and error allocation

Use the same construction for $\sqrt N (V+V^\dagger)$,
now computing $A_2$ with $P_1D_2P_1$ on the secondary
space without hard defects. The finite matrices in the
[second penalty](GATES.md#second-penalty) are the actual
ones at positive $\epsilon,b$. Restrict both ends of
each gate to have no hard defect in a buffer containing
every affected pair. This commutes with **each diagonal
hard test**. Use $N^{-1/2}S_2$ with $S_2=A_2-A_2^\dagger$.
In the absence of hard defects the same cancellation gives
the negative return against $P_1D_2P_1$. Entries left at
order $\sqrt N$ either have secondary defects on both
ends or have at least one hard endpoint. In the latter
case spending a fixed small fraction at that endpoint costs
at most $O(N/(Uh))$ on the other. The order-one tails
from this calculation vanish as $N$ increases.

Two estimates cover the earlier high terms under this
second circuit. The change of $UD_1$ has local size
$O(U/\sqrt N)$ on hard endpoints on **both** sides,
since the gates preserve every diagonal hard test and
each bond summand vanishes off its hard pair subspace.
This costs a vanishing fraction of $Uh$. The change
of the earlier discarded $\sqrt U$ terms has size
$O(\sqrt{U/N})$ and still has a hard endpoint. Its
payment at the opposite endpoint can be bounded by
$O(1/(Nh))$ after assigning a small hard fraction.
For either estimate the constants can depend on
$h,\epsilon,b,t,M,z$.

The remaining bounded terms at fixed parameters cost
arbitrarily little on a clean endpoint if the opposite
one has a high defect, by the two-by-two rule. On locally
regular windows the finite inverse tables converge to (2)
in local size as $h,\epsilon,b$ decrease at fixed $t,M,z$.
Choose these parameters first, then $N,U$ to meet all
the stated bounds, including the finite cone and incidence
factors. Positivity of the large remainders after reserving
the prices follows from the bond inequalities in [the high
proof](GATES.md). If an additional local circuit preserves
each diagonal high test, the payment estimates persist:
in each enlarged cone the entrywise absolute gate product
preserves the sectors of every such test and has bounded
norm. Apply the absolute form bound to this product acting
on the nonnegative amplitudes. Commutation with both
penalties keeps the unallocated positive parts unchanged.

## How to commute with both penalties

For the subsequent circuits work between two unchanged
bit sites bracketing the operation. Check both bit sites
by bit projections, enforce regularity in between at
both ends of every matrix element, and use no controls
outside this interval. All interior hard and secondary
terms annihilate both ends, and crossing switches require
a nonbit at the boundary. Thus the gate commutes with
both penalties term by term and with the diagonal tests.
One can choose the nearest such bounding bits outside a
prescribed support and its buffer up to a fixed extra
distance, and omit the entry if no bits are found. The
choice uses only the interior and the bounding bits and
is unchanged by the move. On wall-code neighbourhoods
nonbit runs have length at most four. For transitions
from these neighbourhoods the convention therefore has
no effect with an extra five sites on each side. The
same holds for any fixed list of bounded modifications
by taking the outer buffer beyond those modifications.

Codex (GPT-6), 2026-12-19. No independent review.
