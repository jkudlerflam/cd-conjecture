# From a critical Ising chain to the staggered-chirality candidate

Consider one physical qubit per site and the uniform Pauli Hamiltonian

\[
H(s)=\sum_j\left[Z_jZ_{j+1}-(1-s)X_j
 +s\left(\tfrac9{16}X_jY_{j+1}+\tfrac7{16}Y_jX_{j+1}-1.755 Z_j\right)\right],
\qquad 0\leq s\leq1 .
\]

This interpolation was chosen for this check. It keeps the Ising exchange fixed and has one varying parameter. At \(s=1\) it gives the four-term Hamiltonian studied in the [collaborators’ field scan](../d2_xy_yx_chirality_imps_20261118/README.md).

## The Ising endpoint

[Exact] At \(s=0\) a rotation by \(\pi\) around \(X\) on odd sites maps the even periodic ring to the critical ferromagnetic transverse-field Ising chain. The continuum theory is one massless Majorana with Virasoro \(c=1/2\). Original one-site translation reverses the Ising order field, the long-wavelength part of \((-1)^j Z_j\).

[Ising perturbation theory] The rotation multiplies both perturbing cross-bonds and the longitudinal field by alternating signs. They carry momentum \(\pi\) in the ferromagnetic frame, so their linear projection onto the critical low-momentum theory vanishes. The remaining first-order perturbation reduces the transverse field from 1 to \(1-s\). It gives the ordered sign of the Ising mass. The Ising description thus predicts a gapped Néel pair just inside \(s>0\). More generally, the only nonidentity relevant translation-even local primary at this Ising point is its energy operator. An ordinary unitary Lorentz-invariant flow from the pure Ising CFT must have \(c_{\rm IR}\leq 1/2\). [Casini and Huerta](https://arxiv.org/abs/cond-mat/0610375)

## Periodic spectra along the interpolation

[Numerical] The table gives full-ring excitation energies above the ground state and the dimensionless staggered weight \(\langle M_N^2\rangle\), with \(M_N=L^{-1}\sum_j(-1)^j Z_j\). At \(s=1/2\) the two lowest states have momenta 0 and \(\pi\) on all three rings.

| \(L\) | \(E_1-E_0\) at \(s=1/2\) | \(E_2-E_0\) | \(\langle M_N^2\rangle\) |
| ---: | ---: | ---: | ---: |
| 8 | 0.007780 | 1.3418 | 0.8666 |
| 12 | 0.001078 | 1.2025 | 0.8637 |
| 16 | 0.000161 | 1.1436 | 0.8608 |

The shrinking vacuum splitting, persistent staggered weight, and gap to the next state support an intervening gapped Néel regime. At \(s=0.95\) the staggered weight is still above 0.86 on all three rings. The changes in the low momenta and weights closer to \(s=1\) depend strongly on length. The small rings do not locate a thermodynamic transition there. At the final point the proposed order parameter is the *staggered chirality*. [Unpinned open-chain calculation](README.md) · [Collaborators’ infinite-chain data](../d2_xy_yx_chirality_imps_20261118/tables/target_ladders.txt#L425)

OpenAI Codex (GPT-6 family) computed the spectra in every one-site momentum sector using all \(2^L\) spin states. The calculation reproduces the critical Ising values \(E_0=-2\csc[\pi/(2L)]\) and \(E_1-E_0=2\tan[\pi/(4L)]\). The other endpoint reproduces the archived \(L=12,16\) ground energies, first gaps, and both order weights to absolute error below \(10^{-10}\). [Ring results](path_rings.json) · [Earlier endpoint data](../qubit_chirality_field_diagram_20261118/results/ed_summary.csv)

Run from the repository root with NumPy and SciPy. A one-thread rerun took 22 seconds and reproduced the saved results byte for byte. The solver reuses the [momentum projectors and bond builder](../../codex/work_C143/ed.py).

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  python3 -B -m contrib.qubit_chiral_unpinned_20261207.path_rings
```

## An established example with hopping over two sites

[Read] The hard-core boson model of Ghosh and Yarlagadda has physical \(d=2\), hopping \(-t_2\sum_j(b_j^\dagger b_{j+2}+\mathrm{h.c.})\), and repulsion \(V\sum_jn_jn_{j+1}\). At quarter filling their phase diagram puts \(V=5t_2>0\) in the regime where all particles occupy one sublattice. Within each selected sector the repulsion vanishes identically and the active sublattice is an ordinary half-filled XX chain with two Fermi points and \(c=1\). Translation exchanges the two sectors. The two sublattice particle numbers are separately conserved, so the even-ring doublet is exactly degenerate wherever these sectors minimize the energy. The hopping explicitly spans two sites of the microscopic chain. [Ghosh and Yarlagadda, Figs. 1 and 2, Sec. VIII and Appendix A](https://arxiv.org/pdf/1304.3007)

The selection can be seen analytically in the infinite-repulsion limit. Put \(N\) particles on a ring of \(L=2M\) sites at a fixed density strictly between zero and one half. Write the ordered coordinates as \(x_i=2q_i+p_i\), \(p_i=0,1\). A hop preserves the cyclic order of the particles and their parity labels. The exclusion rule requires \(q_{i+1}-q_i\geq1\), and each cyclic change \(p_i=1\to p_{i+1}=0\) requires one extra empty site. Removing those \(D\) extra sites gives ordinary hard-core hopping on \(M-D\) sites with a possible boundary twist. The free-fermion energy at available length \(M'\) is \(-2t_2 M'\sin(\pi N/M')/\pi+O(1/M')\). Removing a site has positive limiting energy cost at any fixed partial filling. The two homogeneous choices \(p_i\equiv0,1\) maximize the available length. At quarter filling a pair of interfaces costs \(2t_2/\pi\) in the thermodynamic limit.

With zero chemical potential the single-sublattice energy per physical site is \(-t_2\sin(2\pi N/L)/\pi\), minimized at \(N/L=1/4\). Thus quarter filling arises on minimizing over particle numbers in the infinite-repulsion model. Taking a linear combination of the critical Ising and finite-\(V\) boson Hamiltonians connects the proposed endpoints if only the initial Hamiltonian must have nearest-neighbour range. This specifies a path without asserting a direct transition.

A second soluble example is the folded XXZ chain. Alternating on-site rotations turn its two oppositely magnetized vacua into two Néel vacua. The Hamiltonian then contains \((1-Z_{j-1}Z_{j+2})(X_jX_{j+1}-Y_jY_{j+1})/2\) on four consecutive qubits. The hard-rod Bethe solution gives one partially filled Fermi interval in each vacuum. [Pozsgay et al., Sec. IX](https://arxiv.org/pdf/2105.02252#page=17) · [Rey et al., Eq. 34 and Sec. III.1.3](https://arxiv.org/html/2610.10694v1#S3.SS1.SSS3)

In a related nearest-neighbour model, Nersesyan and Luther obtain two massless Majoranas and a staggered spin-nematic expectation. Their Hamiltonian includes a staggered exchange coefficient \((-1)^j\delta\). Their exact order parameter has a sign set by \(\delta\), so reversing it compares two different microscopic Hamiltonians. [Nersesyan and Luther, Eqs. 2 and 27](https://arxiv.org/pdf/cond-mat/9404063)
