# An exact bound for the microscopic quadratic class

2026-11-28. **[Proved; independently derived and checked by Team B's
auditor.]** This proof is restricted to an exactly quadratic microscopic
fermion Hamiltonian. It is not an obstruction to emergent fermions,
interacting spin chains, or growing logical cells.

## 1. Hypotheses and charge convention

There are `q` canonical complex fermion orbitals on every physical site.
All quadratic normal and pairing terms connect sites at separation at
most `R`, with finite coefficients independent of chain length. The
Hamiltonian is Hermitian and invariant under translation by one physical
site. Write it in Nambu form, up to a scalar,

\[
H=\frac12\sum_k\Psi_k^\dagger\mathcal H(k)\Psi_k,
\qquad
\Psi_k=(c_{k,1},\ldots,c_{k,q},c^\dagger_{-k,1},\ldots,c^\dagger_{-k,q})^T.
\]

The `2q`-dimensional symbol satisfies

\[
\mathcal H(k)=\sum_{r=-R}^R H_r e^{irk},\qquad
H_{-r}=H_r^\dagger,\qquad
\mathcal H(k)=-\tau_x\mathcal H(-k)^T\tau_x.
\tag{1}
\]

Assume its determinant is not identically zero. At each zero momentum
`k_a`, let `P_a` project onto `ker H(k_a)`, of dimension `m_a`. Require
the Hermitian matrix

\[
V_a=P_a\mathcal H'(k_a)P_a\big|_{\ker\mathcal H(k_a)}
\tag{2}
\]

to be invertible. Thus all the zero eigenbranches have nonzero linear
slopes. Multiple branches at the same momentum are allowed; a
determinant-simple-root hypothesis would incorrectly omit the Ising
critical cone at a particle-hole invariant momentum.

The linear modes are the complete gapless infrared content. We count
their usual free unitary compact fermionic CFT central charges, allowing
finite positive and unequal speeds. In the convention used by this
campaign, the total nonchiral charge is

\[
c=(c_R+c_L)/2,
\]

so one nonchiral Majorana fermion has `c=1/2` and one nonchiral complex
fermion has `c=1`. A finite parity-sector projection can change the field
content or boundary sectors; it does not alter this extensive oscillator
count. We do not identify an arbitrary projected or constrained
many-body subspace with this free theory.

**Theorem.** Under these hypotheses,

\[
\boxed{c\le qR.}
\tag{3}
\]

## 2. Laurent-degree proof, including pairing and tilt

Each determinant term in `det H(z)` is a product of `2q` Laurent
polynomials supported in `[-R,R]`. Consequently

\[
P(z)=z^{2qR}\det\mathcal H(z)
\tag{4}
\]

is an ordinary, nonzero polynomial of degree at most `4qR`.
Multiplication by the displayed power of `z` neither creates nor removes
zeros on the unit circle.

At a zero `k_a`, split into the kernel and its orthogonal complement.
The complement block `D_a` is invertible. The Schur complement on the
kernel is

\[
(k-k_a)V_a+O((k-k_a)^2).
\]

It follows that

\[
\det\mathcal H(k)=\det(D_a)\det(V_a)(k-k_a)^{m_a}
 +O((k-k_a)^{m_a+1}).
\tag{5}
\]

Thus the algebraic multiplicity of this unit-circle root is exactly
`m_a`. The analytic coordinate change `z=exp(ik)` has nonzero derivative
there, including at `z=1,-1`. Polynomial root counting gives

\[
N:=\sum_a m_a\le4qR.
\tag{6}
\]

Let `N_R,N_L` be the numbers of positive and negative slopes in all
the matrices `(2)`, with multiplicity. As `k` traverses the circle,
the number of negative eigenvalues of the Hermitian matrix `H(k)`
returns to its starting value. A positive crossing decreases that
number by one; a negative crossing increases it by one. Therefore

\[
N_R=N_L=N/2.
\tag{7}
\]

This spectral-flow argument uses periodicity rather than reciprocity.
In fact a particle-hole partner at `-k_a` has the **same** slope as
the corresponding branch at `k_a`, because its energy is `-E(-k)`.
Pairing those two points as opposite movers would be an error for a
tilted symbol.

The Nambu representation doubles the physical oscillator count.
Each BdG zero eigenbranch contributes chiral charge `1/2`. A generic
pair at `k_a,-k_a` describes one complex chiral field of charge one;
at `k=0,pi`, the real Majorana description gives the same weight
`1/2` for each branch. Hence

\[
c_R=N_R/2,\qquad c_L=N_L/2,\qquad c=N/4\le qR.
\tag{8}
\]

No equal-velocity or inversion-symmetry assumption entered the proof.
The number-conserving subcase also has a shorter proof: its `q`-by-`q`
normal symbol has Laurent determinant width at most `2qR`, and each
pair of complex right/left branches contributes `c=1`.

## 3. Sharpness and normalization checks

For every positive integer `q,R`, take `q` identical independent
normal dispersions

\[
\epsilon_\alpha(k)=\cos(Rk),\qquad \alpha=1,\ldots,q.
\tag{9}
\]

There are `2R` zero momenta. Each has `q` normal branches, or `2q`
BdG branches, and all have slope magnitude `R`. Thus `N=4qR` and
`c=qR`. In real space this is `q` species of hopping at distance `R`,
or `qR` independent sublattice chains. This is a sharpness example
within the stated microscopic range, not a nearest-neighbour spin
chain when `R>1`.

At the usual Ising cone use

\[
\mathcal H_I(k)=(1-\cos k)\tau_z+\sin k\,\tau_y.
\tag{10}
\]

At `k=0` the kernel dimension is two and `V=tau_y`, so there are
one positive and one negative slope. The determinant
`-2+z+z^{-1}` has a double zero at `z=1`. Formula `(8)` gives
`c=1/2`, not `c=1/4` or `c=1`.

The auditor supplied the tilted paired control

\[
\mathcal H_T(k)=2\sin k\,I+\cos k\,\tau_z+\sin k\,\tau_y.
\tag{11}
\]

Its branches are `2 sin k +/- 1`. All four zero momenta
`pi/6,5pi/6,7pi/6,11pi/6` are simple, with slope magnitudes
`sqrt(3)`. The determinant is `1-z^2-z^{-2}`, which exhausts the
degree-four bound for `q=R=1`. There are two branches of each
chirality and `c=1`. The pairing term is nonzero and the symbol has
no reciprocal spectrum at fixed `k`.

These exact identities and their branch multiplicities are reproduced
in [checks.py](checks.py), independently of a polynomial-root solver.

## 4. Flat bands and nonconformal zeros

If `det H(k)` vanishes identically, the polynomial argument cannot
divide it away. More substantively, on an `L`-site periodic chain
the direct-sum BdG matrix then has at least `L` zero eigenvectors.
Its real-Majorana nullity is the same and is even. Each pair of
Majorana zero modes gives an exactly zero-energy complex fermion,
so the many-body ground degeneracy is at least `2^(L/2)` (with the
integer rounding implicit). Fixing total parity costs at most a
factor of two. The complete low-energy system therefore has extensive
zero-mode degeneracy and is not a finite-`c` compact CFT with finite
vacuum degeneracy. One cannot silently discard that physical sector.

Higher-order zero branches can occur when `(2)` is singular. Their
nonlinear dispersion is not the assumed complete `z=1` infrared
theory. They do not create infinitely many Fermi points at fixed
degree, but converting such a multicritical point to a compact CFT
requires a separate argument. The theorem makes no claim about an
interacting perturbation of it.

## 5. What this says about microscopic dimension

For a full on-site Fock space, the physical dimension is `d=2^q`,
so `(3)` reads `c<=R log_2 d` **within that exactly quadratic class**.
A Jordan-Wigner description of one microscopic qubit per site has
`q=1`; the nearest-neighbour quadratic class therefore has `c<=1`.
In a fixed spin basis this class includes arbitrary real coefficients
of `XX,XY,YX,YY` and a `Z` field, after removing scalar and telescoping
terms. The mixed `XY,YX` terms include nonreciprocal hopping. A `ZZ`
term becomes quartic, and transverse single-spin fields carry strings;
they are outside this proof.

No argument substitutes `q=log_2 9` into the current nine-state
construction. Its `n` logical orbitals occupy a cell of `n+1` physical
sites, and arise through interacting virtual processes. Applying the
free determinant theorem to that leading logical symbol gives merely
`c<=n`, exactly its intended leading count. It does not bound `n` by
the microscopic nine-letter alphabet. A smaller alphabet with another
interacting encoding has the same escape from this particular theorem.

For `d=1`, independently of quadratic representations, the `L`-site
Hilbert space is `C`, all repeated bonds are scalar, and every interval
entropy is zero. After subtracting the scalar, the Hamiltonian vanishes.
There is no nontrivial positive-`c` bulk CFT.

## 6. Why compactness and weighted bounds do not complete a no-go

The repository's [compactness analysis](../../smaller_d_unbounded_20261116/COMPACTNESS.md)
proves that normalized finite-dimensional bond space is compact. It
does not prove that the central charge is locally bounded near every
bond, including nonconformal singular limits. A finite-valued function
on a compact set can be unbounded if that missing regularity is absent.
An unbounded-`c` sequence could approach a bond where velocities vanish
or the crossover scale diverges. Coefficients fixed before `L->infinity`
do not forbid either trend across distinct family members.

Likewise a bound on `sum_a c_a v_a` does not bound `sum_a c_a` without
a uniform positive lower bound for the velocities. Algebraically,
`n` sectors with `c_a=1,v_a=1/n` have fixed weighted sum but total
charge `n`. This is a counterexample to the inference, not a claim
that those sectors have already been realized at fixed microscopic `d`.
With unequal chiral velocities the relevant Casimir coefficient has
the corresponding chiral weights; the same missing-lower-bound issue
remains. A Lieb-Robinson upper speed bound supplies the opposite
inequality and does not repair this inference.

Thus the only universal dimension exclusion supplied here is `d=1`.
The quadratic theorem and the separate stationary-marker arguments
exclude particular mechanisms. None proves a literature-wide minimum
`d=9` or excludes all interacting `d=2,...,8` chains.
