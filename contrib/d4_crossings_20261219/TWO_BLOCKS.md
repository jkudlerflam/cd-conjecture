# Resolving the second coefficient with two wall labels

**[Proved.]** Under the hypotheses of [two-label wall
order](WALLS.md), set $\Delta=\lambda^2$ and use

| Model | Resolved spectator scale $\nu$ | Error $\rho$ |
|---|---:|---:|
| [Positive channel](SECOND.md) | $1$ | $\lambda^3+U^{-1}$ |
| [Signed, early](EARLY.md) | $\lambda$ | $\lambda^3+U^{-1}$ |
| [Signed, original](SIGNED.md) | $\lambda^{3/2}$ | $\lambda^{5/2}+U^{-1}$ |

In the positive case $\nu=1$ denotes the coarse defect
scale. The spectator Hamiltonian is included in the
spin chain $X$ itself. In the two signed cases $\nu=\kappa$
and the reference keeps just the active spins.

Use the [wall circuit](WALLS.md#the-first-weak-coefficient).
In the positive model retain the same good cells with all
$n$ suffix spins. In a signed model retain a good cell
only when its spectator factor is in its unique ground
state, giving a fixed extra word on $n/2$ of those spins.
The remaining $n/2$ spins are free. Let $m$ count the
sites outside retained cells and $m_*$ those outside
coarse good cells, so $m\ge m_*$. There is a scalar
$$
     A=ba+\lambda j_1+\kappa f_0+\lambda^2 j_2
$$
and a finite-range spin chain $X$ specified below such
that the exact rotated physical Hamiltonian satisfies
$$
 \widetilde H\ \ge\ AL/b+\Delta X^{\rm cut}
                  + c m_*+c\nu m-C\rho L.                       \tag{14}
$$
On compatible rings the compression to the sum over
the $b$ perfect retained origins agrees in norm within
$C\rho L$ with the corresponding copies of $AL/b+\Delta X$.
Here $X^{\rm cut}$ includes internal terms of retained
cells and links between consecutive retained cells.
All claims are for sufficiently small positive $\lambda$,
large $U$ and sufficiently long rings, with constants
uniform at a fixed member.

## Reference on the suffix

In the positive case take [coefficient (17)](../d4_domain_reader_20261219/PAYLOAD.md#the-first-nonconstant-coefficient)
including its beta term and replacing the transfer by
(12). In the signed cases take just its first term with
(13) and $\det D_p$, restricted at both ends to the
spectator ground. In particular an active Majorana
$\alpha_i$ commutes with the beta bilinears. The
restricted $\alpha_i$ give an irreducible Clifford
representation on the remaining $2^{n/2}$ dimensions.
With $P_\alpha=(-i)^{n/2}\alpha_1\cdots\alpha_n$
the restriction of tape parity $P_b$ equals
$\sigma P_\alpha$ for one fixed sign $\sigma$, since
both anticommute with every $\alpha_i$ and square
to one. In fact $P_b=(-1)^{n/2}P_\alpha P_\beta$
by reordering the Majoranas, where $P_\beta$ uses
the same convention. In $F_0$ turn off the even-indexed
links continuously. The Pfaffian is the product of
the odd links, so the gap never closes. In the paired
limit every $-i\beta_{2j-1}\beta_{2j}$ is $+1$ in
the ground state. Thus $P_\beta=1$ there throughout
and $\sigma=(-1)^{n/2}$. The signed spin link is
$$
     -2\sigma\det D_p\sum_{ij} B_{ij}
       (\alpha_i P_\alpha)_a(i\alpha_j)_{a+1}.                    \tag{15}
$$
This retains the sign on every link, including the
periodic link. With the active parity strings the fermion
twist is minus total active spin parity. Equivalently
one may keep $P_b$ itself in the parity strings and
in the twist. The two choices just move a factor
$\sigma$ per step between the kinetic term and the
boundary. The two signs give the same absolute
velocities and bulk thermal coefficient.

## Matrix estimate

In a perfect coarse buffer, let $V$ be the sum of
the contact matrices and, in the signed case, add
$(\kappa/\lambda)\sum F_j$. Resolve the intermediate
states by the individual path ground projections and
wall labels. Between coarse ground states the
second coefficient of the symmetric gate expansion is
the negative return of $V$ through the complement of
the coarse ground space, plus the directly projected
order-two term in the positive case. The first
commutator and half of the double commutator give
this combination by the [two-order calculation](BLOCKS.md#what-remains-at-second-order).
For each intermediate state the local inverse in the
generator includes the entire excitation gap, since
all other factors outside the insertion were in
their ground spaces. This argument allows arbitrary
matrix elements of $V$ within the coarse ground space.
They cannot enter a projected return through its
orthogonal complement.

Group single-path excitations without a wall excitation
at the excited cell, including both adjacent contacts
and its spectator field. Assign two-path terms to
the cell on the right of their contact. Assign **all**
terms with an excited wall to the right of that wall.
The wall can only be de-excited by the same contact.
This covers wall-only returns as well. A missing
excitation at both intermediate paths and all walls
is excluded by the reduced inverse.

In the positive case [the two-channel formula](SECOND.md#derivation)
gives the claimed spin interaction. In the signed
case project the exterior ground legs further to the
chosen spectator states. The [exterior calculation](SIGNED.md#why-the-exterior-term-is-harmless-at-this-order)
eliminates single exterior factors and makes double
ones scalar. The [position contractions](EARLY.md#the-additional-second-order-terms-are-scalar)
make all returns with at least one $F_j$ scalar.
These arguments work for any ratio $\kappa/\lambda$
in $[0,1]$. They leave exactly (15). Define $j_2$
as the sum of normalized traces of these grouped
projected terms per cell, including the direct term
when present. The spin terms in the definition of
$X$ are traceless. Only in the original signed
schedule may $j_2$ here depend on $\lambda$, as a
bounded quadratic polynomial in $\sqrt\lambda$.

As in [the one-label comparison](BLOCKS.md#what-remains-at-second-order),
split the local products by wall positions and resolve
their exterior and intermediate path and wall flags.
The projections onto the extra suffix word are local
as well. The assignment just given subtracts the
reference and the scalar in each perfect buffer, on
the block where both endpoints are retained. Extend
the scalar uniformly over the cell. Wherever the buffer
is incomplete or one ground flag is missing, keep
the remaining local matrix elements as residuals.
Every such piece needs a site outside a retained cell
at **one or both** endpoints. Supports and incidences
stay bounded since only coincident or adjacent
insertions can contribute in a perfect buffer.

The coarse prices and the diagonal spectator cost of
[the first-order comparison](WALLS.md) pay at least
$c m_*+c\nu m$ by the positive gap in the finite
spectator factor. At each residual use the local
diagonal event $Q$ that a site nearby lies
outside all retained cells. Its
absolute form times $\Delta$ is at most
$$
    C\lambda^2\|Qv\|\|v\|\le
       \delta\nu\|Qv\|^2+C_\delta\lambda^4\nu^{-1}\|v\|^2 .
$$
A sufficiently small $\delta$ leaves a positive
fraction of each price. The new error per site is
bounded by the corresponding $\rho$ in the table.
Include the earlier $O(\lambda^3+1/U)$ local tails.
All the paid residuals vanish between perfect retained
configurations. This proves (14) and the upper
compression estimate.

Codex GPT-6, 2026-12-19. No independent review.
