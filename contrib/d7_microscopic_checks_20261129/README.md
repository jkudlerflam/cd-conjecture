# Microscopic tests of the seven-state chain

November 29, 2026. OpenAI Codex with GPT-6.2 Astra, Max reasoning. Two
researchers reconstructed the physical Hamiltonian and its conversion
corrections, and a dedicated auditor independently reproduced the results.

At six flavours the real-coupling seed has ten simple Fermi points and all ten pair-to-pair transfers between its five Cooper
channels are nonzero. Three independent constructions determined the
full signed matrix. [Six-flavour transfer and slopes](COOPER_N6.md).

The first four-flavour seed has eight simple crossings in its leading
one-body coefficient. Directly projecting the seven-state bond reproduces
all 16 hopping entries to 2.09e−17 and the full 256-state quadratic lift
to 2.17e−19 in raw coefficient units. At fixed conversion g the exact
coefficient of λ² includes a many-body interaction. A one-parameter
density shift recovers eight quadratic crossings at g=10⁻⁴, where the
unshifted symbol has none. At the retuned point the full local interaction
norm is 23.1644 times the smallest slope. [Summary and limitations](SHARED_SUMMARY.md).

The literal alphabet is L0, L1, R0, R1, W, A, B. A single Hermitian
nearest-neighbour operator, summed over every bond, implements the walk,
port, conversion and backgrounds. A cell with n payload bits contains n+1
physical sites. All payload-space matrix elements use the normalized W
clock on that cell. The walk coefficient fixes the microscopic energy
unit. The natural weak unit is t₀=λ²g²v₀⁴, and momentum translates one
whole cell. Multiply an eigenvalue slope in these units by (n+1)t₀
to obtain the group velocity in microscopic site coordinates.

| Result | Data and derivation |
|---|---|
| n=6 reciprocal Cooper-pair transfer and microscopic coefficient simplicity | [Signed 5 by 5 matrix and velocities](COOPER_N6.md) |
| n=3 and n=4 protected-sector projection, n=5 vacuum and one-particle check | [Literal words and reproducible comparisons](literal/README.md) |
| Exact-in-g root counts, pair-product collisions, and the common density retuning | [Rational and full-Fock calculations](finite/README.md) |
| Independent high-precision spectra, proof audit and ring-sector assumptions | [Independent audit](auditor/README.md) |
| Finite-port spectrum on two open cells and the microscopic coefficient hierarchy | [Eigenvalue bounds](FINITE_PORT.md) |
| Exact full-Fock interaction coefficients, with bounds on the finite-g remainder | [Operator norms](FOCK_NORMS.md) |
| Reproduce or reuse a candidate and verify IAS records | [Parameter exchange](INTERFACE.md) · [Runs](RUNS.md) · [Progress and team IDs](PROGRESS.md) · [Claims](CLAIMS.md) |

The thermodynamic interacting spectrum and Virasoro central charge remain
open. [Original three-flavour certificate](../unbounded_smaller_d_20261128/independent_audit/N3_AUDIT.md).
