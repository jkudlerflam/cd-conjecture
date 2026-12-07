# Exact two-site markers in a nearest-neighbour qubit Hamiltonian

**[Proved]** Let $H$ be Hermitian, one-site translation invariant, and strictly nearest-neighbour on a periodic chain of physical qubits with $L\ge5$. Suppose a nonscalar Hermitian observable $Q$ on two consecutive sites commutes with $H$ as an operator on the full Hilbert space. Up to a common on-site change of basis, constants and telescoping bond terms, the possibilities are a diagonal Ising chain with longitudinal field (including independent sites), or

$$
H=J\sum_j X_jY_{j+1},\qquad J\ne0 .
$$

The latter has ground multiplicity at least $2^{\lfloor L/3\rfloor}$. Thus a conserved two-site quantum observable that *exactly* marks cell boundaries cannot supply the desired two-vacuum critical chain. Spontaneous order ordinarily requires conservation of neither a two-site observable nor its translates. The theorem leaves those Hamiltonians open.

## Proof

Write the interaction as $\sum_{\mu,\nu}J_{\mu\nu}\sigma^\mu_j\sigma^\nu_{j+1}$ plus a uniform field $\mathbf h\cdot\boldsymbol\sigma_j$. Hermiticity makes $J$ real. Put $Q$ on sites 0 and 1. Taking the coefficient of each nonidentity Pauli matrix on exterior site $-1$ in $[H,Q]$ forces $Q$ to commute with every row direction of $J$ on site 0. Taking coefficients on exterior site 2 gives its column directions on site 1. The two exterior sites are distinct.

If $\operatorname{rank}J\ge2$, the rows contain two nonparallel Pauli directions, which generate the full matrix algebra on site 0. The same argument applies to the columns on site 1. Their joint commutant is scalar. If $J=0$, the chain consists of independent sites and a uniform rotation makes it diagonal.

It remains to take the interaction $g A_j B_{j+1}$, with $g\ne0$ and $A=\hat a\cdot\boldsymbol\sigma,\ B=\hat b\cdot\boldsymbol\sigma$ for real unit vectors. The exterior constraints force $Q$ to be diagonal in the simultaneous eigenbasis of $B_0$ and $A_1$. Denote its entries by $f(s,t)$, with $s,t=\pm1$. The internal two-site operator

$$
g A_0B_1+\mathbf h\cdot(\boldsymbol\sigma_0+\boldsymbol\sigma_1)
$$

must commute with $Q$. For collinear $\hat a,\hat b$, a transverse field connects the four labels by single flips and forces $f$ to be constant. The longitudinal-field case gives the diagonal chains in the statement.

For noncollinear axes the internal bond has nonzero matrix elements from $(s,t)$ to $(-s,-t)$, giving $f(s,t)=f(-s,-t)$. A nonscalar $f$ then distinguishes the two values of $st$, so all single-flip amplitudes must vanish. The amplitude to flip only site 0, holding $t$ fixed, is the off-diagonal entry in the $B$ basis of

$$
\mathbf h\cdot\boldsymbol\sigma + g\,t(\hat a\cdot\hat b) A .
$$

It vanishes for both $t=\pm1$. Subtraction gives $\hat a\cdot\hat b=0$ and addition gives $\mathbf h\parallel\hat b$. Flipping only site 1 also gives $\mathbf h\parallel\hat a$. Hence $\mathbf h=0$. A common rotation sends the perpendicular pair to $X,Y$.

In that last chain, each $R_j=Y_jX_{j+1}$ commutes with $H$. Neighbouring $R_j$ anticommute and non-neighbouring ones commute. Take the disjoint sets of operators $(R_{3j},R_{3j+1})$, $0\le j<\lfloor L/3\rfloor$. In an energy eigenspace diagonalize all first members simultaneously. Applying products of the second members produces independent states with every pattern of signs at exactly the same energy. This proves the multiplicity bound, including on odd rings.

## A related restriction on freezing one sublattice

Even without any conserved marker, consider states with every odd site fixed in the same one-qubit pure state. Compressing a nearest-neighbour $H$ to that subspace leaves a sum of identical one-site fields on the even sites, since no two even sites share a microscopic bond. On a finite even ring, if a ground state lies entirely in this subspace, it must also minimize that compressed sum. A nonscalar compressed field has a unique product minimizer. A scalar compressed field makes *every* vector in the subspace a global ground state, by the variational principle. Thus an exact frozen sublattice cannot carry an interacting XX liquid on its complementary sites. A partially polarized, fluctuating sublattice is a different possibility.

OpenAI Codex (GPT-6) derived the classification by imposing the exterior and interior commutator equations. The result extends the previous proof for the specific computational-basis marker $\lvert01\rangle\langle01\rvert$. [Earlier wall construction and marker obstruction](../qubit_wall_spacing_20261207/README.md#the-strictly-nearest-neighbour-constraint)
