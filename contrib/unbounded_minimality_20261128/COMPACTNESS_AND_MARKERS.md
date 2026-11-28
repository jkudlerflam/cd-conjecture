# Exact scope of dimension, compactness and marker obstructions

2026-11-28. **[Proved; independently checked by `/root/independent_audit`.]**
The manager supplied the rank-one separator and normalized XX example;
the auditor derived each independently. The compactness reduction and
rank-one qubit observation are restatements of the
[existing compactness note](../smaller_d_unbounded_20261116/COMPACTNESS.md).
No independent human review is claimed.

## 1. The only unconditional dimension exclusion established here

For physical d=1, the L-site Hilbert space is
`(C^1)^(tensor L)=C`. A Hermitian two-site bond is a real scalar a and the
periodic Hamiltonian is `H_L=L a I`. Removing this irrelevant constant gives
the zero operator on a one-dimensional space. There is no excitation,
entanglement or nontrivial finite-velocity critical bulk. In particular this
cannot realize positive unitary Virasoro c. This argument does not exclude
any d>=2.

## 2. What compactness does and does not prove

Remove constants, telescoping bonds `A tensor I-I tensor A`, and a common
positive scale. The remaining finite-dimensional real coefficient sphere
`K_d` is compact. Let `C_d` be its bonds with the specified unitary compact
infrared theory. No closedness of `C_d` or continuity of c is assumed.

The two assertions below are equivalent:

1. `c(h)<=B(d)<infinity` for all `h in C_d`.
2. Every `h_* in K_d`, including nonconformal points, has a neighborhood U
   and finite B_U bounding c on `U intersect C_d`.

The forward implication is immediate; the reverse follows from a finite
subcover of `K_d`. Thus compactness reduces the problem to local boundedness;
it supplies none of that dynamical premise. A proposed unbounded sequence
must accumulate at a point with no such local bound, and that point may
be nonconformal. This is consistent with arbitrarily small but positive
velocities or growing crossover lengths, with each member held fixed
before taking its own thermodynamic limit.

Likewise, an inequality `sum_a c_a v_a <= C(d)` alone cannot bound
`sum_a c_a`. A lower bound `v_a>=v_min>0` would yield
`sum_a c_a<=C(d)/v_min`; without it, the positive numbers
`c_n=n, v_n=1/n^2` already show the missing logical implication.
These numbers are an arithmetic example, not a constructed lattice family.
An upper Lieb-Robinson velocity bound cannot replace a lower velocity bound.
A hypothetical bound on `sum_a c_a/v_a` is different: appropriate upper
velocity control would then suffice. Thermal and Casimir coefficients have
different velocity weights and cannot be interchanged in this argument.

## 3. Small velocities with a bounded coefficient spread at d=2

Consider the one-site-TI nearest-neighbour qubit Hamiltonian

```
H_mu = -(1/2) sum_j (X_j X_(j+1)+Y_j Y_(j+1))
       -(mu/2) sum_j Z_j,       |mu|<2.
```

With `n=(1-Z)/2` and the standard Jordan-Wigner convention, removing the
constant gives the one-particle dispersion `epsilon(k)=mu-2 cos(k)`.
It has two simple Fermi points, the exactly free compact c=1 limit, and

```
v(mu) = 2 sqrt(1-mu^2/4).
```

In the physical representative used by the earlier compactness note,
`J_xx=J_yy=-1/2` and `b_z=-mu/2`. Normalization divides H by
`kappa(mu)=sqrt(1/2+mu^2/4)`. Thus `v(mu)/kappa(mu)` tends to zero as
`mu -> 2` from below although kappa tends to `sqrt(3/2)`.
The limiting dispersion is `2-2 cos(k)=k^2+O(k^4)`, so this endpoint has
dynamical exponent two and is outside the stipulated finite-velocity CFT class.

There are two independent real couplings before fixing the common positive
scale (exchange and field), or one ratio after that scale is removed. In
the stated Pauli basis there are three nonzero literal monomials: XX, YY
and Z. Near mu=2 their absolute coefficient spread tends to two. Small
velocity therefore does not require a large ratio of microscopic
coefficients. This fixed-c example neither establishes unbounded c nor
disproves any proposed c bound; it disproves a uniform positive velocity
floor over this normalized fixed-d class.

## 4. Conserved rank-one onsite markers are exact separators

Let `H_L=sum_j h_(j,j+1)` be a fixed Hermitian nearest-neighbour chain and
let `P_j` be the same rank-one onsite projector at every site. Assume
`[H_L,P_j]=0` separately for every j. Fix a simultaneous marker sector,
so each site is in `P_j` or `Q_j=I-P_j`. Let every gap between marked
sites contain at most M unmarked sites, with M finite and independent of L.
It may depend on the chosen family member.

**Lemma.** In this fixed sector H is exactly a tensor sum of Hamiltonians
on disjoint intervals of at most M unmarked sites, plus constants.

**Proof.** Write `P=|m><m|`. Compress each term to the fixed sector.
A bond adjacent to a marked site becomes, for example,

```
(Q tensor P) h (Q tensor P)
    = [Q (I tensor <m|) h (I tensor |m>) Q] tensor P.
```

It acts only on the unmarked endpoint. A bond between two marked sites
is scalar. Bonds between unmarked sites stay inside one interval. There
is no term joining the intervals across a marked site. The global
commutators make this compression an exact invariant restriction; it is
not a projected low-order effective Hamiltonian. No individual-bond
commutator premise is needed. This proves the tensor-sum decomposition.

With one-site TI and a fixed marker projector there are only finitely many
interval Hamiltonians (one for each permitted finite length). Their positive
excitation gaps have a positive minimum when any exist. More directly,
Heisenberg evolution of an operator in an interval never leaves that
interval, at any time. Any exact interval ground-state degeneracies are
static, independent local modes. Such a sector does not supply dispersive,
positive-velocity compact-CFT modes by repeating its finite cells.

This does **not** assert an entropy bound for an arbitrary entangled choice
inside an extensively degenerate ground space. It says that those choices
do not create propagating modes. Nor does it exclude a critical marker-free
sector, unbounded intervals, a higher-rank marker carrying virtual states,
mobile or contextual markers, or a collective boundary grammar. In
particular, the current markerless nine-state construction uses conserved
bond-boundary information, not fixed rank-one onsite separators.

For d=2 there is an even simpler restriction: a rank-one P and its rank-one
complement make every joint marker eigenspace one-dimensional. Commuting
with all `P_j` forces H to be diagonal in a product basis. This excludes
that exact stationary-marker architecture at d=2; it is not a qubit no-go.
