# Strictly nearest-neighbour qubits from critical Ising to a doubled liquid

**Status.** We found a microscopic candidate and a mechanism that would give two period-two vacua with Virasoro $c=1$ per vacuum. The thermodynamic endpoint and a direct transition from the unbroken Ising point remain unverified. All physical sites in this note are qubits, all bond terms connect neighbours, and all couplings are invariant under one-site translation.

## The four-term candidate

The following one-parameter path keeps the microscopic range fixed throughout:

$$
H(s)=\sum_j\left[ Z_jZ_{j+1}-(1-s)X_j+
s\left(\tfrac9{16}X_jY_{j+1}+\tfrac7{16}Y_jX_{j+1}-1.755Z_j\right)\right],
\qquad 0\le s\le1 .
$$

At $s=0$ this is the critical antiferromagnetic transverse-field Ising chain. Its critical vacuum is translation invariant, $c=1/2$, and its staggered spin expectation vanishes. The $s=1$ candidate has three bond monomials and one field. An order parameter is the staggered chirality $M_\kappa=L^{-1}\sum_j(-1)^j(X_jY_{j+2}-Y_jX_{j+2})$ on an even ring. The observable spans three sites and the Hamiltonian still acts on neighbours. Translation takes $M_\kappa$ to $-M_\kappa$. A bulk value $m_\kappa\ne0$ implies at least two pure vacua, and translation gives each the same central charge.

**[Numerical]** The collaborators prepared one chirality branch on an infinite chain, released the initial pin and obtained $\lvert m_\kappa\rvert=0.15281$ at bond dimension 200, with late-window estimates $6\,dS/d\log\xi=1.085$–$1.093$. Independent unpinned open chains gave positive staggered correlations through 40 sites, while their successive-length entropy slopes were $3.06$ and $2.60$ at bond dimension 128. At the midpoint of the path even rings up to 16 sites support a Néel doublet with a gap above it. The onset of the extra critical mode along this path and the number of thermodynamic vacua at the endpoint remain open. [Collaborators' calculation](../d2_xy_yx_chirality_imps_20261118/README.md) · [Unpinned correlations and entropy](../qubit_chiral_unpinned_20261207/README.md) · [Exact starting point and path spectra](../qubit_chiral_unpinned_20261207/ISING_PATH.md)

## How a doubled critical phase could arise

The collaborators' symmetric two-valley chain at hopping phase $\pi/2$ has a particularly explicit field-theory proposal. The inter-valley pair $P$ has momentum $\pi$, so $T$ reverses its sign. A relevant $g_4(P^2+P^{\dagger 2})$ can pin its phase to one of two values separated by $\pi$. This gaps the total phase mode. If the relative mode stays massless, it contributes $c=1$ **within each sign choice**. The two vacua form a direct sum. The critical mode comes from the two-valley dispersion and its surviving relative fluctuations. Here ordering removes one boson from the two-mode parent liquid. A separate unbroken $c=1/2$ Ising Hamiltonian supplies a starting point for a uniform lattice interpolation.

The symmetric weak-pairing parameters, the detuned phase-$1.53$ candidate for $c=2$, and the four-term point above have different energy scales and measurements. For the symmetric weak-pairing case the estimated locking length is thousands of sites, longer than the 512-site microscopic data. New two-body scattering asymptotics give a joint low-density limit in which a surviving relative mode is plausible. Finite-density matching, a nonzero connected microscopic $g_4$, and the absence of further ordering remain necessary. [Two-valley derivation, exact two-body check and microscopic parameters](QUARTET.md) · [Collaborators' write-up](../collaborator_notes/qubit_c2/notes_qubit_c2.tex#L197)

A direct unitary Lorentz-invariant RG flow whose only ultraviolet theory is the Ising CFT obeys $c_{\rm IR}\le1/2$. Spontaneously selecting a translated vacuum by itself cannot account for an additional massless mode. A lattice path can cross another transition that softens extra excitations, or a first-order boundary. Finding such an ordered critical endpoint and establishing a direct transition are distinct questions. [Casini and Huerta, entropic $c$-theorem](https://arxiv.org/abs/cond-mat/0610375)

## Results on alternatives

- **[Proved, free-fermion path]** An Ising chain with uniform DM exchange develops a gapless Fermi sea after its two gapped Néel vacua melt. At a soluble $c=1$ endpoint the spin correlator decays as $r^{-1/2}$ and the connected bond correlator as $r^{-2}$. All finite-support order parameters cluster. [Exact spin and bond correlations](EXACT.md) · [Antal, Rácz and Sasvári](https://arxiv.org/abs/cond-mat/9612047)
- **[Proved, conserved local markers]** A nonscalar conserved two-site observable in a uniform nearest-neighbour qubit chain forces either a diagonal Hamiltonian up to rotation, or an orthogonal exchange $\sum XY$ with exponentially many ground states. This rules out shrinking an exactly frozen bond-marker construction to a single interacting qubit bond. A fluctuating order parameter such as $M_\kappa$ evades the hypothesis. [Classification and independent derivation check](LOCAL_MARKERS.md)
- **[Proved at the specified effective order]** Starting from the staggered checkerboard in the blockaded model, ordinary hopping gives an attractive second-order two-hole coefficient. A density-dependent spin flip adds repulsion along with a compulsory spin-flip term. At its tuned saturation point the pure-sublattice Hamiltonian has a quadratic-or-softer excitation. A stable finite-density liquid requires additional evidence. [Calculation and physical-basis check](NEEL_HOLES.md)

In related published models the doubled cell has a different origin. Nersesyan and Luther put a staggered coefficient in the microscopic bond. In the periodic Gauss-law supersolids of Sharma and Mueller, a chosen pattern of static charges sets the modulation. For the magnetized Heisenberg chain with uniform DM coupling studied by Chan *et al.*, the observed staggered Ising phases and the Luttinger liquid occupy separate regions. [Nersesyan and Luther](https://arxiv.org/abs/cond-mat/9404063) · [Sharma and Mueller, Sec. III D](https://arxiv.org/pdf/2406.19565#page=8) · [Chan et al.](https://arxiv.org/abs/1708.03670)

## Odd and even periodic rings

**[Numerical]** The microscopic four-term endpoint was diagonalized in every physical translation momentum and both spin parities. An odd ring frustrates a pattern of primitive period two. If the bulk has a positive domain-wall energy, the odd-ring excess

$$
d_L=E_0(L)-\tfrac12[E_0(L-1)+E_0(L+1)]\qquad (L\ {\rm odd})
$$

should tend to that cost, with critical and momentum-quantization corrections possible. The classical antiferromagnetic Ising chain with exchange one gives exactly two. The critical antiferromagnetic transverse-field Ising chain gives zero in the limit, with $E_{\rm even}=-2\csc[\pi/(2L)]$ and $E_{\rm odd}=-2\cot[\pi/(2L)]$ in these units.

On even rings the chirality operator preserves spin parity and changes momentum by $\pi$. We measure the gap $\Delta_\pi$ to the lowest state at that momentum and parity, the normalized matrix element $\lvert\langle k+\pi|M_\kappa|k\rangle\rvert$, and the full weight $\langle M_\kappa^2\rangle$. For two translation-related ordered vacua with $m_\kappa\ne0$, their momentum combinations should have an order matrix element tending to $\lvert m_\kappa\rvert$. A small opposite-parity gap tests a different channel. The microscopic ring calculation uses a uniform rotation about $Z$ to make the plane exchange diagonal plus DM. This rotation leaves $M_\kappa$, parity and the physical momentum unchanged.

The odd-ring excess changes sign. At $L=9,11,13,15,17$ it is $-0.00438,-0.00714,-0.00758,-0.00733,-0.00381$, followed by $+0.00164$ at $L=19$ and $-0.00096$ at $L=21$. There is no resolved positive domain-wall energy over these sizes. At $L=12,16$ the ground state is unique and the same-parity $\pi$ gaps are $0.03118,0.02557$. On the three largest even rings the two ground states both have even spin parity and momenta $k=\pm 4\pi/L$. Their separation is $8\pi/L$. A staggered chirality probe connects each ground state to a different momentum block. [Eight- to eighteen-site spectra](rings_08_18.json) · [Nineteen- to twenty-two-site spectra](rings_19_22.json)

| $L$ | Gap to the lowest state at $k+\pi$ | $\lvert\langle k+\pi\vert M_\kappa\vert k\rangle\rvert$ | $\langle M_\kappa^2\rangle$ |
| ---: | ---: | ---: | ---: |
| 18 | 0.04931 | 0.02125 | 0.02806 |
| 20 | 0.03874 | 0.02393 | 0.02141 |
| 22 | 0.02802 | 0.02603 | 0.01710 |

The $\pi$ gap decreases and the order matrix element rises across these three sizes, while the total squared order falls. A translation-related vacuum doublet and a nonzero limiting order parameter remain unresolved. The finite-ring doublets alone supply no evidence for a second thermodynamic vacuum.

OpenAI Codex (GPT-6) carried out the analytic and numerical studies. For $L=8$–11, direct diagonalization in the original Pauli frame reproduces the ground energies. At $L=8,10$ it also reproduces the chirality matrix elements and full weights. The $L=12,16$ weights reproduce the earlier field scan. The command below took seven seconds for the first eleven sizes on two local workers, using NumPy and SciPy. The analysis script verifies the saved values against the independent small-matrix and critical-Ising controls. [Solver](odd_rings.py) · [Independent checks](check_rings.py) · [Larger-ring Typhon recipe](odd_rings.job.json)

The $L=19$–22 extension took 14 min 37 s on four Typhon CPUs (Slurm 17873131, exit 0). At $L=22$ the translation and parity blocks together span all $4{,}194{,}304$ states. The largest eigenvector residual across these four rings was $4.35\times10^{-10}$ or smaller. The downloaded cluster snapshot agreed byte-for-byte with the committed solver, its dependency and the recipe.

~~~sh
python3 -B -m contrib.qubit_strict_doubling_20261207.odd_rings /tmp/qubit-rings.json 8 9 10 11 12 13 14 15 16 17 18 --workers 2
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -m contrib.qubit_strict_doubling_20261207.check_rings
~~~

For the scoped test in which the **total** staggered bond charge is conserved, we classified the allowed qubit bonds and compared charge sectors at 153 parameter points. [Staggered bond charge](LOCAL_MARKERS.md#conserving-the-total-staggered-bond-charge) · [Overview of the Néel example, the nine-state entropy count and the collaborators’ qubit vacuum analysis](../translation_breaking_and_c_20261207/README.md)
