# Primary-source and mechanism ledger

Opened 2026-11-28 by `/root/alternate_routes` (GPT-6 Astra / Max).
This is a scoped search record, not a literature-wide smallest-d claim.
The statements below distinguish papers read from original deductions.

| Source opened | What is established or stated there | Cost or missing step for this campaign |
|---|---|---|
| [Lahtinen–Ardonne, 1504.07044v3](https://arxiv.org/html/1504.07044v3), equations (1)-(3), (5)-(9) | **[Read]** Qubit cluster strings of support A yield `so(N)_1`, `c=N/2`; `N=A` on the Ising cut and `N=A-1` on the field cut. Dual Ising chains have parity-correlated boundary conditions. | Original support grows with N. The exact minimal contiguous block b=A-1 and its cost are newly proved in RESULTS, not asserted by the paper. Dropping boundary-sector coupling can change the CFT's primary content. |
| [Latorre–Sierra, 2403.17242v2](https://arxiv.org/abs/2403.17242v2) | **[Read, abstract]** States the nearest-neighbour `c_max<=d-1` conjecture. | A conjecture is not a proof excluding d=2,...,8, and the growing-range cluster family is outside the specified nearest-neighbour class. |
| [Zhou–Aharonov, 2102.02991v2](https://arxiv.org/html/2102.02991v2), Definitions 1-4, Theorem 2, Table 1 | **[Read]** Strongly universal 1D nearest-neighbour simulators with eight-dimensional particles exist. The interactions are spatially varying and the result explicitly gives up translation invariance. Resources depend polynomially on finite target size and requested precision. | Supplies an exact state count below nine for finite-target simulation, not a one-site-TI fixed-bond unbounded-c CFT. The August 28, 2026 revision was checked; do not silently cite the obsolete title as the current revision. |
| [Kohler–Piddock–Bausch–Cubitt, 2003.13753v2](https://arxiv.org/html/2003.13753v2), Theorems 1.1-1.2, Definitions 2.3-2.6 | **[Read]** Fully TI 1D universal simulator families use repeated adjacent-site and one-body operators. Parameters include penalty and output energy scales, and in one family a phase encoding the finite target. Universality quantifies separately over each finite target and accuracy. | No small physical-d count was extracted here. More importantly, the cited quantifiers alone do not supply one fixed interaction for a full thermodynamic target family; RESULTS gives an exact Ising warning. |
| [Wei–Liang, 1512.06775](https://arxiv.org/abs/1512.06775) | **[Read, abstract]** Reviews d=8 nearest-neighbour non-TI Hamiltonian computation; gives d=5 with three-site interactions and a d=8 three-site construction of period two. | Computation in a prepared initial state is not a ground-state CFT theorem. The reported small-d variants also lose range or one-site TI. |
| [Bravyi et al., 1203.5801v2](https://arxiv.org/abs/1203.5801v2) | **[Read, abstract]** The spin-1 Motzkin construction has a highly entangled frustration-free ground state, logarithmic half-chain entropy, and a polynomially closing gap. | Entropy and gaplessness alone do not identify unitary compact Virasoro c or the required z=1 bulk dynamics. |
| [Chen–Fradkin–Witczak-Krempa, 1707.02317](https://arxiv.org/abs/1707.02317) | **[Read, abstract]** Studies spin-1/2 Fredkin and spin-1 Motzkin ground-state continuum symmetries; DMRG finds low-energy dynamical exponents about 3.2 and multiple dynamics. | These are useful small-d nonrelativistic alternatives, not supplied examples of the target compact z=1 CFT. Do not reinterpret a logarithmic entropy coefficient as c without the dynamical identification. |

Repository sources read: `AGENTS.md`, `CONTRIBUTING.md`, the complete
campaign specification; `smaller_d_unbounded_20261116/COMPACTNESS.md`;
`minimal_d_unbounded_audit_20261117/{README,PROOF,SOURCE_LEDGER}.md`;
the original markerless README and literal seven-state files; modified
`markerless_all_n_20261118/{README,DERIVATION,SCOPE_AND_SIMPLICITY}.md`.
Original d=9/10 and modified all-n d=9 hypotheses are kept separate.

The local four-state example here is independently derived and checked
from finite CAR matrices; it is not a new unbounded-c literature claim.
The strongest surviving small-d route in this audit is to realize an
appropriate multiband symbol with physical background controls and then
establish the interacting theory. A failed pair-sum sufficient test or
a failed fixed-parameter carrier scan cannot exclude this route.
