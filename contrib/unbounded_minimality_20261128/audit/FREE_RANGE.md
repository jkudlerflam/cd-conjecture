# Sharp free-fermion range bound, with a tilted nearest-neighbour check

2026-11-28. **[Proved; independently derived and cross-checked with
`/root/restricted_obstructions`.]** This statement concerns an exactly
quadratic microscopic fermionic Hamiltonian. It does not apply to a
general interacting spin bond simply because a low-energy calculation
produces an effective quadratic symbol.

## Hypotheses and root count

There are q complex fermionic orbitals per microscopic site and a
Hermitian, one-site translation-invariant quadratic Hamiltonian of
fermionic displacement range R. In the Nambu basis its Bloch matrix
is a 2q by 2q Laurent polynomial

    H(z)=sum_(r=−R)^R H_r z^r,       z=exp(ik).

Assume `det H` is not identically zero and every eigenvalue that vanishes
does so linearly, with finite nonzero derivative. Every gapless sector is
then one of these free branches. The full q-orbital onsite Fock space
has dimension 2^q; a constrained Hilbert space is a different hypothesis.

The polynomial `z^(2qR) det H(z)` has degree at most 4qR. At a unit-circle
root the vanishing order of the determinant is the number of vanishing
linear eigenbranches (including coincident branches). Consequently

    N=sum_(zero momenta k) dim ker H(k) ≤4qR.

Rellich's local analytic eigenvalue parametrization can be used at a
degenerate Hermitian crossing; sorting eigenvalues by size is unnecessary
and can misleadingly replace linear crossings by absolute values.

Periodic spectral flow gives N_R=N_L: as k makes one circuit, the
negative inertia returns to its initial value. Each upward crossing
reduces it by one and each downward crossing increases it by one.
The particle-hole relation duplicates a generic physical complex chiral
branch at k and −k with the **same** slope. A self-conjugate real branch
at 0 or π is a Majorana branch. Thus each Nambu crossing contributes
one half to its chiral Virasoro charge:

    c_R=N_R/2, c_L=N_L/2, c=c_R=c_L=N/4≤qR.

Here c is the usual total nonchiral charge, not c_R+c_L. Unequal positive
speeds do not change this count. Pairing, momentum asymmetry, and a
tilt proportional to the identity are allowed. An identically flat zero
band, higher-order touching, noncompact continuum, or an interacting
sector is outside the clean theorem.

For number conservation the q by q symbol gives an even shorter proof:
there are at most 2qR ordinary zero crossings, each physical chiral
complex crossing has weight one, and c is half their number. The bound
is sharp: q uncoupled dispersions `cos(Rk)` have c=qR.

This implies c≤1 only for the exact quadratic, one-orbital, range-one
subclass. A general qubit NN spin Hamiltonian need not be quadratic
under Jordan-Wigner. Moreover a fermionic displacement-R term generally
becomes a spin string over R+1 sites, so growing R is not physical spin NN.

## A literal equal-coefficient qubit check with pairing and tilt

Let X,Y,Z be Pauli matrices and use
`c_j=(product_(l<j) Z_l)(X_j+iY_j)/2`. The spin bond

    h=(Y⊗Y+X⊗Y−Y⊗X)/2

has three real Pauli monomials with equal nonzero coefficient magnitudes.
It maps, on an open chain, to

    sum_j [(1/2−i)c_j†c_(j+1)−(1/2)c_j†c_(j+1)†+h.c.].

In the stated Fourier convention its Nambu matrix is

    H(k)=2 sin k I+cos k τ_z+sin k τ_y,
    E±(k)=2 sin k±1.

There are four nullity-one zero momenta
`−5π/6,−π/6,π/6,5π/6`. Slopes are ±sqrt(3), twice each, so c=1.
The exact Laurent determinant is

    det H(z)=1−z²−z^(−2).

This is a normalization and sharpness check, not a new high-c model.
The script independently compares the literal three-site spin and
fermionic matrices entry by entry and checks the Laurent determinant.
It specifically prevents incorrectly counting each BdG zero as a
complete nonchiral fermion or forcing ±E symmetry at the same k.
