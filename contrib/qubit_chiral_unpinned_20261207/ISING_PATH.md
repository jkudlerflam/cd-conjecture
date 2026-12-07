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

The calculation resolves every one-site momentum and uses all \(2^L\) spin states. It reproduces the critical Ising values \(E_0=-2\csc[\pi/(2L)]\) and \(E_1-E_0=2\tan[\pi/(4L)]\). The other endpoint reproduces the archived \(L=12,16\) ground energies, first gaps, and both order weights to absolute error below \(10^{-10}\). [Ring results](path_rings.json) · [Earlier endpoint data](../qubit_chirality_field_diagram_20261118/results/ed_summary.csv)

Run from the repository root with NumPy and SciPy. The solver reuses the [momentum projectors and bond builder](../../codex/work_C143/ed.py).

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  python3 -B -m contrib.qubit_chiral_unpinned_20261207.path_rings
```

## An established example with hopping over two sites

The hard-core boson model of Ghosh and Yarlagadda has physical \(d=2\), hopping \(-t_2\sum_j(b_j^\dagger b_{j+2}+\mathrm{h.c.})\), and repulsion \(V\sum_jn_jn_{j+1}\). Away from half filling the large-repulsion phase selects one sublattice. Within each selected sector the repulsion vanishes identically and the active sublattice is an ordinary XX chain. At quarter filling the active sublattice is half filled, with two Fermi points and \(c=1\). Translation exchanges the two sectors. The hopping explicitly spans two sites of the microscopic chain. [Ghosh and Yarlagadda, Fig. 1 and Appendix A](https://arxiv.org/pdf/1304.3007)
