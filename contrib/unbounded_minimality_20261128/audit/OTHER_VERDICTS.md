# Independent scope verdicts

2026-11-28. Derivations independently checked by `/root/independent_audit`.
These verdicts do not establish a literature-wide minimal microscopic d.

## A-01: d=1 is exactly trivial

**[Proved.]** `(C^1)^(tensor L)=C`; every Hamiltonian is scalar, the only
pure state has interval entropy zero, and there are no local excitations.
For a repeated scalar bond h the periodic energy is Lh. There is no
nontrivial finite-velocity conformal bulk and no positive unitary compact
Virasoro c. This is the only dimension-only exclusion established here.

## A-02: a conserved rank-one site separates an NN chain

**[Proved; researcher 1 independently derived the same lemma.]** Suppose
`[H,P_j]=0` for all j, where P has rank one. Fix a pattern of P-sites and
its complementary Q=I−P sites. Compress H into that invariant sector.
A bond touching a P-site becomes an operator on the other site times
the scalar marker state. A P−P bond is scalar. Therefore H is a tensor
sum of independent Q-interval Hamiltonians with endpoint fields.

If the gaps between P-sites are bounded by M, there are finitely many
interval types for a fixed one-site-TI NN bond. Every positive interval
excitation gap therefore has a positive minimum. Degenerate interval
ground spaces remain exactly uncoupled; their operators acquire no
propagation across markers. This excludes a finite-velocity conformal
bulk carried through that fixed pattern. M may depend on the chosen
family member, since it is finite before the thermodynamic limit.

One must not assert an area law for every vector in the resulting
degenerate ground space: arbitrary entangled superpositions are possible.
Nor does this exclude the marker-free sector, a marker of rank greater
than one, nonconserved marker positions, longer-range interactions, or
an emergent marker encoding. At d=2, individually conserved rank-one
P_j and Q_j make H diagonal in the product basis, an even stronger
special case. This is an architectural obstruction, not d≥9.

## A-03: exact contiguous blocking has an exponential state cost

**[Proved; researcher 2 independently derived the same statement.]**
Consider the nonzero A-site Pauli strings in the Lahtinen–Ardonne
cluster Hamiltonian, with all lattice translations. Under a uniform
contiguous block of b original qubits, an A-site string can intersect

    1+ceil((A−1)/b)

blocks. This maximum is achieved by a string starting at the last site
of a block. Thus termwise NN support on the blocked lattice is equivalent
to `b≥A−1`, and its full physical block dimension is `2^b≥2^(A−1)`.

Necessity holds for the full operator, not just this displayed grouping:
if b<A−1, a translated Pauli string has nonidentity action on at least
three blocks. Tensor-product Pauli strings are linearly independent,
and none of the other cluster, XX, or Z terms cancels its coefficient.
No sum of two-block operators can reproduce it. Conversely b=A−1
places every original term within one or two neighboring blocks.

The paper's h=0 series has N=A and c=N/2, hence the minimal literal
blocking costs `d_block=2^(N−1)`. Its J=0 series has N=A−1 and costs
`2^N`. This bound applies only to uniform contiguous blocking without
truncation, ancillas, duality, or changing the Hilbert space. It is not
a lower bound on every possible exact or low-energy NN simulation.
The paper's dual Ising chains have parity-dependent nonlocal boundary
couplings; treating those as a local physical d=2 chain loses that
finite-size sector structure. Merely stacking N qubits at each new
site instead costs 2^N states.

## A-04: compactness needs local boundedness at singular bonds

**[Proved logical reduction; not a physical no-go.]** A compact normalized
bond space K_d does not bound a function defined only on its conformal
subset C_d. The precise missing statement is local c-boundedness near
every point of K_d, including nonconformal points. Such neighborhoods
give a finite global bound by a finite subcover. Conversely any global
bound implies them. The toy function c(x)=1/x on C=(0,1] inside compact
K=[0,1] illustrates the logical failure, without being a lattice model.

For actual normalized qubit bonds, there is not even a uniform positive
conformal velocity lower bound. Consider

    H_mu=−(1/2)sum_j(X_jX_(j+1)+Y_jY_(j+1))
         −(mu/2)sum_j Z_j,              |mu|<2.

Jordan-Wigner gives epsilon(k)=mu−2 cos k, c=1 and
`v=2sqrt(1−mu²/4)`. Removing the scalar and normalizing the coefficient
representative by `kappa=sqrt(1/2+mu²/4)` gives velocity v/kappa,
which tends to zero as mu→2 from below. The limiting dispersion is
quadratic at k=0, not conformal. The nonzero Pauli coefficient ratio
tends only to two: a small emergent velocity need not mean a large
microscopic coefficient hierarchy. This example proves no unbounded c;
it identifies a missing premise in a proposed bound.

In particular a bound `sum_a c_a v_a≤B` cannot bound total c without
appropriate lower velocity control: n sectors with c_a=1 and v_a=1/n
have total n and the weighted sum one. Each velocity is positive for
each fixed n. This is an arithmetic consistency example, not a claimed
fixed-d realization. A bound involving `sum_a c_a/v_a` is different:
an upper velocity bound would then suffice. The Casimir coefficient
and thermal coefficient must not be interchanged.

## A-05: finite simulation accuracy is not an IR transfer theorem

**[Proved; researcher 2 proposed and the auditor independently checked.]**
Let `H_delta=−sum XX−(1+delta)sum Z` and split its field evenly across
the repeated NN bond. The bond distance from delta=0 is delta. Weyl's
inequality gives maximum finite-chain ordered-eigenvalue error ≤L delta.
For any fixed size cutoff M and tolerance epsilon choose
`delta=epsilon/M>0`; all sizes L≤M are approximated to that tolerance.
Nevertheless fixed positive delta gives a nonzero bulk quasiparticle
mass 2delta and c=0, while delta=0 is the critical Ising chain with c=1/2.
The first admissible periodic many-body excitation may depend on the
fermion parity sector; the mass is the unambiguous quantity used here.

This refutes the inference from a finite-target universal simulator
to a fixed-bond thermodynamic CFT. It does not exclude a simulator
with an additional uniform infrared-stability theorem.
