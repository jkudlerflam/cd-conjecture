# Selecting staggered chirality from the ends of a qubit chain

**[Numerical]** We test whether pinning two short boundary segments can select a chiral vacuum for an entanglement measurement at $\delta=1/8$, $h=1.755$. The finite-chain slopes depend strongly on bond dimension. The calculations leave the thermodynamic single-vacuum Virasoro central charge undetermined.

## Hamiltonian and measurement

On an open chain of physical qubits the measured Hamiltonian is

$$
H_\eta=\sum_{j=0}^{L-2}
  \left(\frac{9}{16}X_jY_{j+1}+\frac{7}{16}Y_jX_{j+1}+Z_jZ_{j+1}\right)
  -1.755\sum_{j=0}^{L-1}Z_j
  -\eta(q_0+q_{L-4}),
\qquad q_i=\frac{(-1)^i}{2}(\kappa_i-\kappa_{i+1}),
\qquad \kappa_i=X_iY_{i+2}-Y_iX_{i+2}.
$$

Indices start at zero. Each pin occupies the first or last four sites, and each interior bond retains the physical one-site translation-invariant nearest-neighbor interaction. The measured central plaquette starts at $i=(L-4)/2$. The spin parity $P=\prod_jZ_j$ is conserved for either pin strength. The antiunitary $A=(\prod_{j\,\mathrm{odd}}Z_j)K$, where $K$ is complex conjugation in the $Z$ basis, maps $H_\eta$ to $H_{-\eta}$ in the same spin parity and changes the sign of $q_i$. A positive endpoint response is possible on a finite chain even when the thermodynamic order parameter vanishes. [Symmetries](../../qubit_chirality_field_diagram_20261118/THEORY.md)

We used the collaborators' TeNPy spin-chain implementation in the original physical Pauli basis, with complex, parity-conserving finite DMRG. For each length and parity we optimized a seeded product state at successively larger bond dimensions $\chi=32,64,96$. The two strengths use matched random seeds. A mixer was active only at the start of the first stage, and each measured state was canonicalized after optimization. Energies are total variational expectation values of the full pinned Hamiltonian. [Model](../../d2_xy_yx_chirality_imps_20261118/scripts/ims.py) · [Calculation](pin.py)

We average the cut entropy, in nats, over $3L/8\le l\le 5L/8$. A successive-size slope is $\Delta\bar S/\Delta\bar X$, with $X(l)=\tfrac16\log[(2L/\pi)\sin(\pi l/L)]$ averaged over the same cuts. This comparison uses the even-parity branch at every length. In a sufficiently long chain within one conformal vacuum the leading coefficient is $c$, subject to boundary and finite-size corrections. [Analysis](analyze.py)

## Weak end field

At $\eta=0.10$, the even-parity trial state has lower energy at each length for all three bond dimensions. At $\chi=96$ the paired energies and the weaker-field order profile give the following values.

| $L$ | Even energy | Odd energy | Even left $q$ | Even middle $q$ | Odd middle $q$ | Even $\bar S$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | −33.2313869053 | −33.2313701142 | 0.37758 | 0.00804 | 0.00553 | 1.48187 |
| 48 | −49.4809029741 | −49.4808985296 | 0.37200 | 0.01248 | 0.01164 | 1.56316 |
| 64 | −65.7302640482 | −65.7302601246 | 0.36997 | 0.02910 | 0.02826 | 1.68404 |

The entropy slopes between successive lengths are $(1.05,0.90)$ at $\chi=64$ and $(1.20,2.51)$ at $\chi=96$. The original $\chi=32$ branch gives negative slopes. On the even 64-site chain, increasing $\chi$ from 64 to 96 changes the middle $q$ from $0.06525$ to $0.02910$ and increases $\bar S$ by $0.0881$. The largest final-sweep change in TeNPy's mean cut entropy on these six $\chi=96$ states is $8.8\times10^{-5}$. The even–odd energy splitting measures spin parity. The staggered-chirality operator preserves this parity, so the splitting cannot be used to count chiral vacua.

At matched $\chi=64$ the differences between the end-pinned and unpinned even-parity mean entropies are $+0.0822,-0.0001,-0.0616$ for $L=32,48,64$. The sign and magnitude of the difference both depend on length. [Unpinned data](../chiral.json)

## Stronger end field

We increased the same end field to $\eta=0.25$ in the even sector at all three lengths and also optimized the odd sector at $L=64$. At $\chi=96$ the even-sector endpoint response has almost doubled and the center response has changed sign.

| $L$ | Even energy | Even left $q$ | Even middle $q$ | Even $\bar S$ |
| ---: | ---: | ---: | ---: | ---: |
| 32 | −33.4129000662 | 0.75179 | −0.00336 | 1.39377 |
| 48 | −49.6617250517 | 0.75123 | −0.00498 | 1.52849 |
| 64 | −65.9107545620 | 0.75088 | −0.01070 | 1.67213 |

At $L=64$ the odd trial has energy $-65.9107280347$, middle $q=-0.01152$, and $\bar S=1.65952$. The even-sector entropy slopes are $(1.87,2.44)$ at $\chi=64$ and $(1.98,2.98)$ at $\chi=96$. Both positive pin strengths polarize the ends. The interior response and the inferred entropy slopes vary with the pin strength and the bond dimension, so these calculations do not identify the thermodynamic selected vacuum or its central charge.

## Checks and reproduction

At $L=8$ we independently formed the physical Hamiltonian and every $q_i$ as dense tensor products of standard Pauli matrices. We diagonalized both parity blocks for $\eta=\pm0.10,\pm0.25$ and compared the ground energies and the five signed $\langle q_i\rangle$ to the TeNPy estimates. Across these eight tests the maximum energy difference was $1.1\times10^{-14}$ and the maximum order-profile difference was $5.1\times10^{-14}$. The field-reversed profiles flip sign in the dense results. For the longer runs we used one start per sector and report the full truncation ladder. TeNPy issued canonical-norm warnings within several stages, after which the script explicitly canonicalized the state before measuring. At $L=64$ all four final $\chi=96$ trials had a last-sweep mean entropy change above the requested $3\times10^{-7}$. The variational error in each energy is unknown. [Measurements and diagnostics](boundary_results.json)

From the repository root, pass either [weaker-field recipe](pin.job.json) or [stronger-field recipe](stronger.job.json) to `python3 tools/typhon/typhon.py submit` after a fresh run name. Use the driver's `status`, `logs`, and `fetch` commands for that run. The job IDs were 17871470 (6 CPUs, 4 min 51 s) and 17871489 (4 CPUs, 4 min 40 s). Both completed with exit code 0:0 on IAS typhon-node4 using Python 3.13.5, NumPy 2.1.3 and TeNPy 1.1.1. The second submission exposed the pin strength and list of length/parity sectors as command-line parameters. Running `python3 contrib/qubit_chiral_unpinned_20261207/boundary/analyze.py` reproduces the summaries from the recorded data. OpenAI Codex (GPT-6 family) implemented the pin, carried out the Pauli check and analyzed the data. There was no independent human review.
