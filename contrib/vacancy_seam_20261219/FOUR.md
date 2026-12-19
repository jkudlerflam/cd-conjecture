# Four mobile states with a large exact ground multiplicity

**[Proved, using the static computer-assisted certificate.]**
Add one uncoloured vacancy to the [period-1379 qutrit bond](../d3_flat_wall_20261219/LARGE.md).
Take the literal pair lift, keeping both halves of the
site price in the occupied block. Hopping into the vacancy
has amplitude $-t$ for each of $0,1,W$, and the material bond
has prefactor $J>0$. This is a one-site translation-invariant
Hermitian nearest-neighbour chain with exactly four states.
Use $N=1379M$ occupied particles and half filling $L=2N$.
At sufficiently small **fixed** $J/t$ and all sufficiently
large $M$ the absolute minimum at this count has precisely
1378 data sites between successive walls in **material**
order. Its physical ground degeneracy is at least
$$
       \frac{D^M-(M-1)D^{M/2}}M,\qquad D=2^{687}.             \tag{40}
$$
Every distinct energy in that material layout has the same
lower bound on its multiplicity. In particular the ground
entropy per physical site in this ensemble has lower limit
at least $687\log(2)/(2\cdot1379)$. These qubits have **zero**
dynamics. A residual entropy is not a central charge.

## Selecting the layout

Every wall flag in material order is invariant on the cover.
Write $b=1379$, $n=b-1$ and take the endpoint fields and
any fixed price in the interval of the linked certificate.
A cell of one W followed by $m$ data sites costs
$\mu+E_m$ at full contact. Its excess over the selected
density times $m+1$ is at least $\sigma|m-n|$ for $m\ne n$,
with $\sigma=2\cdot10^{-13}$. The wall-free excess is at
least $\sigma N-3/N$ for large $N$. These are static
material inequalities.

Use [(37)](DEFECT.md) on all wrong cells together, replacing
their total length by correct cells. There are no ports to
cut. The terms at a wall act on either the left or right
data interval, or give a scalar half-price. Thus assigning
each component to its own cell on its original contact
satisfies the tensor decomposition, including for adjacent
walls. The retained exterior sum is unchanged. Its lists
match on all internal positions of the retained runs and
at all unchanged joins. The error is bounded by $J\eta$
times a constant times the total replaced length, which
is at most $(b+1)\sum_{\rm wrong}|m-n|$. This leaves a
gap of at least $J\alpha\sigma\sum_{\rm wrong}|m-n|/2$
for sufficiently small $J/t$, uniformly in the pattern.
For the wall-free case apply (37) with both entire systems
in the second factor. The error is $J\eta O(N)$, again
absorbed. The cyclic energy comparison costs $O(t/L)$,
so selection survives on the physical ring.

## What survives cyclic identification

In every length-$n$ data interval the $n-4$ strings
$Y_i X_{i+1}$, $2\le i\le n-3$, commute with **each**
material bond separately. They therefore commute also
with all contact projectors times these bonds and with
the charge hopping on the cover. As in the
[static algebra calculation](../d3_flat_wall_20261219/README.md#the-gap-hamiltonian-and-its-multiplicity),
their commutation form over the two-element field is the
invertible adjacency matrix of an even path. Pairing
generators into canonical anticommuting pairs by binary
elimination gives the full matrix algebra of $687$ qubits
with an identity on the remaining factors. This holds on
the whole data space, since the generators are Pauli
unitaries there and the algebra of the canonical pairs is
simple. Choose identical identifications on all cells.

The physical subspace of the union of rotated layouts is
unitarily equivalent to the invariant subspace in one layout
under the stabilizer of its wall positions. Indeed average
a stabilizer-invariant vector over the $b$ orthogonal layouts
with normalization $b^{-1/2}$, and invert by restriction
and rescaling. The stabilizer shifts by one cell and has
order $M$. Its generator permutes the $D$-dimensional
factors cyclically. In this factorization the Hamiltonian
is $I\otimes H_{\rm rest}$ and the stabilizer acts by
$S\otimes R$ with $S$ the cyclic permutation of these
factors. In fact after removing $S$ the action commutes
with their full matrix algebra. Also $R^M=I$ and $R$
commutes with $H_{\rm rest}$.

At any eigenvalue, a character of $R$ present there may
be paired with the opposite character of $S$. Every such
character of $S$ occurs at least (40) times, since
$\operatorname{Tr}S^j=D^{\gcd(j,M)}$ and all nonidentity
powers have at most $M/2$ cycles. This proves the claimed
exact bound without inferring degeneracy from a small
twist energy. Translation in physical space is retained
throughout.

Codex GPT-6, 2026-12-19. Analytic deduction, no independent
review. The [static script and output](../d3_flat_wall_20261219/LARGE.md#certificate)
are the only computer-assisted input.
