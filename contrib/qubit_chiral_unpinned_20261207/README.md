# Unpinned open chains at the staggered-chirality point

We test the four-term physical qubit Hamiltonian at $\delta=1/8,\ h=1.755$. With open ends and Pauli operators the Hamiltonian is

$$
H=\sum_{j=0}^{L-2}\left[\frac{9}{16}X_jY_{j+1}
 +\frac{7}{16}Y_jX_{j+1}+Z_jZ_{j+1}\right]-1.755\sum_{j=0}^{L-1}Z_j.
$$

Every physical site sees the full uniform field, including both ends. We use zero chirality field throughout initialization, optimization and measurement. The real-frame open Hamiltonian follows by rotating site $j$ about $Z$ by $j\pi/2$. Its bond has $J_x=[\delta+(-1)^j]/2$, $J_y=[\delta-(-1)^j]/2$, and $J_z=1$. This change of basis reverses the sign of each physical chirality and leaves the product of two chiralities invariant. [Gauge derivation](../qubit_chirality_field_diagram_20261118/THEORY.md)

**[Numerical]** With no chiral pin, both spin parities show positive staggered-chirality correlations through 40 sites on the 80-site open chain. At bond dimension 128, the finite-size entropy slopes are 3.06 and 2.60 on successive lengths. These results support chiral correlations in the unperturbed model and leave the thermodynamic order parameter and infrared central charge unresolved. [Higher bond dimensions and longer chain](#higher-bond-dimension-check)

The same Hamiltonian is the endpoint of a uniform deformation from the critical Ising chain. A separate calculation measures how far chirality selected at the two ends extends into the chain. [Ising interpolation](ISING_PATH.md) · [Boundary-field response](boundary/README.md)

## Measurement

For $\kappa_i=X_iY_{i+2}-Y_iX_{i+2}$, define $q_i=(-1)^i(\kappa_i-\kappa_{i+1})/2$. A staggered chiral expectation $\langle\kappa_i\rangle=(-1)^i m$ gives $\langle q_i\rangle=m$. We measure the full two-point function $C_L(r)=\langle q_i q_{i+r}\rangle$ for even $4\le r\le L/2$, with the combined operator support centered on the chain. The chosen real state has zero one-point chirality because the operator is imaginary in the real frame. A superposition of two ordered vacua can have a nonzero long-distance two-point function. The sign and magnitude of the finite-chain correlator can also depend on the distance to an open end.

We use the project's finite two-site parity-conserving DMRG and staggered-chirality contraction. For each length we start separately in both eigenvalues of $P=\prod_j Z_j$, using a random real state within the parity block. Each state is optimized first at $\chi=32$, then at 64. A real symmetry-preserving density-matrix mixer is used in the first two sweeps. The fixed-$\chi$ stopping rule requires at least three sweeps without the mixer, total-energy drift below $2\times10^{-9}$ and drift below $2\times10^{-5}$ in entropy averaged over the 13 central cuts. Each stage is capped at seven sweeps without the mixer. All reported cut entropies use natural logarithms. [Solver](../../codex/work_C190/z2dmrg.py) · [Chirality contraction](../vdelta8_rerun_20261125/scripts/meas/kappa.py)

## Independent normalization check

At $L=8$, dense diagonalization in each parity block of the **original physical Pauli Hamiltonian** checks the variational energies and the four-term operator product for $C_8(4)$. The exact energies are $-8.81462435785044$ (even) and $-8.83428753119032$ (odd), and the corresponding correlators are $+0.1148621316$ and $-0.0003116572$. The largest absolute differences are $5.4\times10^{-15}$ in energy and $9.5\times10^{-12}$ in the correlator.

## Finite-chain results

The table gives total variational energies and selected centered correlators at $\chi=64$. The same spin-parity branch has lower energy at both bond dimensions for each length. The last column compares the stopping rule above at fixed $\chi=64$. The small parity splittings do not count chiral vacua. The chirality operator preserves spin parity.

| $L$ | Parity | Energy | $C_L(8)$ | $C_L(16)$ | $C_L(L/2)$ | Stopping rule met |
|---:|:---|---:|---:|---:|---:|:---|
| 32 | even | −33.196011906 | 0.02933 | 0.00734 | 0.00734 | yes |
| 32 | odd  | −33.195945135 | 0.03126 | 0.00770 | 0.00770 | yes |
| 48 | even | −49.446295035 | 0.02128 | 0.01646 | 0.02022 | yes |
| 48 | odd  | −49.446330770 | 0.02134 | 0.01636 | 0.01950 | no |
| 64 | even | −65.696008259 | 0.02773 | 0.01524 | 0.01519 | no |
| 64 | odd  | −65.695990340 | 0.02813 | 0.01533 | 0.01532 | no |

At $L=64$ on the lower even branch, $C_{64}(r)$ ranges from 0.01372 to 0.01977 over even $16\le r\le32$, with substantial oscillations. The two bond dimensions give $C_{64}(32)=0.00999,\ 0.01519$. The staggered one-point function vanishes to numerical precision on every measured real state. For comparison, the published infinite-chain variational value at $\chi=200$ gives $|m|^2=0.02335$. The finite-chain correlators remain sensitive to boundaries and truncation. [Infinite-chain ladder](../d2_xy_yx_chirality_imps_20261118/tables/target_ladders.txt)

**Entropy.** In the lower-energy parity at each size, the central-quarter average entropy is 1.39965, 1.53968 and 1.65748 at $\chi=64$. Fitting successive sizes to the open-chain one-cut formula gives slopes of 2.06 and 2.45. At $\chi=32$ the same slopes are 0.76 and 1.10. Here each slope is $\Delta\bar S/\Delta\bar X$, with $X(l)=\tfrac16\log[(2L/\pi)\sin(\pi l/L)]$ and both means over $3L/8\le l\le 5L/8$. These slopes vary by more than one unit on increasing $\chi$. The open chains therefore leave the proposed $c=1$ infrared value undecided.

At $\chi=64$ the largest absolute last-sweep energy change among the six states was $1.81\times10^{-7}$, and the largest last-sweep discarded weight was $7.27\times10^{-7}$. The final energy separation is $6.68\times10^{-5},\ 3.57\times10^{-5},\ 1.79\times10^{-5}$ at the three lengths. Sweep drift does not bound the full variational error. The calculation used one random start per parity and length.

## Reproduction and provenance

OpenAI Codex (GPT-6 family) wrote the driver and cross-checked the new contraction against dense diagonalization of the physical Hamiltonian in both parities. There was no independent human review. The generated file stores all cut entropies, all measured correlators and their four constituent contractions, per-sweep convergence diagnostics, seeds and small-chain validation results. [Driver](check.py) · [Typhon recipe](chiral.job.json) · [Measurements](chiral.json)

From the repository root run `python3 tools/typhon/typhon.py submit FRESH_RUN_NAME contrib/qubit_chiral_unpinned_20261207/chiral.job.json`, then use the driver's `status`, `logs` and `fetch` commands. The seed for each random state is $120700+10L+p$ with $p=0,1$. Run `chir-locked-obc-20261207a` (Slurm 17871282) completed in 3 min 59 s on three CPUs of typhon-node6 with exit code 0:0. Its standard-error log was empty. The output used Python 3.13.5, NumPy 2.1.3 and threadpoolctl 3.5.0.

## Higher-bond-dimension check

**[Numerical]** A fresh calculation used the same Hamiltonian, zero pin, random seeds and centered two-point operator at $L=48,64,80$ in both physical spin parities. Each state passed through $\chi=32,64,96,128$. After each mixer-free sweep we measured the energy of the actual variational state, the central-quarter entropy, and every $C_L(r)$. At $\chi=128$ the stopping rule required at least four sweeps, a last-sweep change below $2\times10^{-9}$ in total energy, below $2\times10^{-5}$ in the averaged entropy, and below $2\times10^{-5}$ in the largest change among the measured correlators. The final column gives the variance of the full physical Hamiltonian divided by $L$.

| $L$ | Parity | Energy at $\chi=128$ | $C_L(L/2)$ | Averaged entropy | Sweeps | Stopping rule met | $\mathrm{Var}(H)/L$ |
|---:|:---|---:|---:|---:|---:|:---|---:|
| 48 | even | −49.4463185790 | 0.020530 | 1.565210 | 4 | yes | $9.72\times10^{-8}$ |
| 48 | odd  | −49.4463535475 | 0.019842 | 1.551725 | 4 | yes | $9.29\times10^{-8}$ |
| 64 | even | −65.6961003894 | 0.016438 | 1.698870 | 7 | yes | $5.10\times10^{-7}$ |
| 64 | odd  | −65.6960834044 | 0.016625 | 1.710395 | 6 | yes | $5.22\times10^{-7}$ |
| 80 | even | −81.9456271323 | 0.016215 | 1.802672 | 6 | no | $1.10\times10^{-6}$ |
| 80 | odd  | −81.9456325168 | 0.016112 | 1.795932 | 7 | yes | $1.08\times10^{-6}$ |

All three lower-energy branches satisfied the stopping rule. The $L=80$ even state reached the time budget with last-sweep changes of $2.57\times10^{-9}$ in energy, $7.60\times10^{-7}$ in mean entropy and at most $9.92\times10^{-8}$ in the correlator. The maximum local eigenproblem residual in the final sweep was about $10^{-9}$ across all six states. Finite bond dimension remains a separate source of error.

At $L=80$ in the lower odd sector, $C_{80}(40)$ increased from 0.00647 to 0.01409, 0.01581 and 0.01611 on the four bond dimensions. At $\chi=128$, the longest-distance correlations agree to 2% between $L=64$ and 80. The mean of $C_L(r)$ over the same fixed separations $r=16,18,20,22,24$ is 0.01519, 0.01748 and 0.02124 on the three lower branches. The small changes between $\chi=96$ and 128 strengthen the finite-distance signal. The size dependence and boundaries limit extrapolation to a bulk plateau.

| $\chi$ | Entropy slope $48\to64$ | Entropy slope $64\to80$ |
|---:|---:|---:|
| 32 | 1.104 | 0.373 |
| 64 | 2.445 | 1.811 |
| 96 | 2.921 | 2.393 |
| 128 | 3.057 | 2.602 |

The open-chain entropy slopes exceed one at the largest bond dimensions. Holding parity fixed at $\chi=128$ gives slopes 2.777 and 2.783 (even), and 3.297 and 2.293 (odd). Changing the selected parity with length therefore cannot account for the discrepancy with the infinite-chain entropy slope near one. The measurements concern different lengths and scaling procedures. They leave an asymptotic one-boson interpretation open. The energy secants from the lower branches, $[E(L_2)-E(L_1)]/(L_2-L_1)$, are $-1.01560918$ and $-1.01559576$ at $\chi=128$, near the infinite-chain energy per site $-1.01560833$ at $\chi=200$. These open-chain secants retain finite-size and end corrections.

The repeated $L=8$ dense check passed in both parities. The six workers used one numerical thread each on typhon-node6. Run `chir-obc128-20261207a` (Slurm 17871385) completed in 21 min 14 s with exit code 0:0 and empty standard error. Reproduce using the same project driver with `extend.job.json`. Running `python3 contrib/qubit_chiral_unpinned_20261207/analyze_extension.py` prints the tabulated quantities directly from the recorded output. [Extension driver](extend.py) · [Typhon recipe](extend.job.json) · [All six measurement records and dense check](extension/) · [Analysis](analyze_extension.py)
