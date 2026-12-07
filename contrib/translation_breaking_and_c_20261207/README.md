# Translation symmetry breaking and central charge in spin chains

A one-site translation-invariant Hamiltonian can have several pure ground states related by translation. The central charge relevant to the $c$–$d$ conjecture is the Virasoro $c$ of the gapless degrees of freedom in a chosen vacuum. In the frozen nine-state chain at $n=9$, ten different cell origins each have the same predicted $c=9$. For physical qubits, a published model realizes two vacua with $c=1$ per vacuum using hopping over two sites. The strictly nearest-neighbour example investigated here remains open.

There is also an exact finite-range qubit construction in which enlarging the cell increases the central charge *inside one vacuum*. A falling domain wall has an extra possible position in the larger cell, changing the low-energy theory from $SU(2)_1$ to $SU(3)_1$. [Qubit cell Hamiltonian and sector selection](../qubit_wall_spacing_20261207/README.md)

## The smallest doubled cell

**[Proved]** On an even ring take Pauli spins, physical $d=2$, and a single uniform bond $H=J\sum_j Z_jZ_{j+1}$ with $J>0$. Each bond reaches $-J$ when its spins are opposite. Choosing the first spin fixes the rest, giving the two Néel patterns $A={\uparrow\downarrow\uparrow\downarrow}\cdots$ and $B={\downarrow\uparrow\downarrow\uparrow}\cdots$. One-site translation $T$ exchanges them and $T^2$ fixes each. A pair of domain walls costs $4J$, so the selected vacua have primitive period two and a gap. Two physical states suffice, and $J$ sets the energy unit.

On this finite ring the ground states are exactly degenerate. The combinations $(|A\rangle\pm|B\rangle)/\sqrt{2}$ have momenta $0$ and $\pi$. Either gives the same local expectations as the equal mixture in the infinite-chain limit. A staggered field taken to zero *after* that limit selects one pure Néel vacuum. This is spontaneous breaking of one-site translation. More generally, a pure vacuum of primitive period $b$ has $b$ distinct translates. A finite ring may have a unique lowest momentum eigenstate as the splitting between the translated phases tends to zero with size.

Growing the selected period at fixed $d$ requires additional physics. For a classical nearest-neighbour bond energy on $d$ letters, a periodic word is a closed walk on a directed graph with $d$ vertices. Splitting the walk at repeated vertices writes its mean bond energy as a length-weighted average of simple-cycle means. Repeating a minimum-mean simple cycle thus gives a ground pattern of period at most $d$. Longer patterns can tie at degeneracies. In the frozen quantum construction a head moves inside each cell. In the original uncoupled-cell Hamiltonian this gives the length-dependent energy per site $[\nu-2\cos(\pi/(b+1))]/b$, in units of the head hopping. Tuning its chemical potential $\nu$ selects the spacing. [Classical cycle construction](https://doi.org/10.1016/0378-4371(90)90111-5) · [Collaborators’ cell energy and selection window](../collaborator_notes/unbounded_c/notes_unbounded_c.tex#L106)

## How to count the modes in the frozen nine-state chain

One head and $n$ binary data sites form a cell of length $b=n+1$. On a ring of length divisible by $b$, the selected tiling has $b$ possible origins. Conserved two-site projectors mark the boundary bonds, so states with different origins belong to orthogonal sectors. $T$ cycles through them. Within **one** origin, the data sites supply $n$ fermionic orbitals per cell. The leading quadratic Hamiltonian has $n$ right-moving and $n$ left-moving simple Fermi crossings at the certified members. Linearization gives $n$ massless channels of $c=1$ each. The collaborators inferred the central charge from this band count and the stability assumptions for the resulting Luttinger liquid. An entropy measurement of the microscopic chain is still outstanding. [Boundary projectors and band certificates](../markerless_d9_d10/README.md) · [Collaborators’ low-energy derivation, §§6.1–6.2](../collaborator_notes/unbounded_c/notes_unbounded_c.tex#L238)

At the decoupled-mode fixed point the two counts can be written schematically as

$$
\mathcal H_{\rm low}\simeq
\bigoplus_{r=0}^{b-1}
\left(\bigotimes_{\alpha=1}^{n}\mathcal H^{(r)}_\alpha\right).
$$

The direct sum labels mutually exclusive cell origins. The tensor factors describe modes that can be excited together within origin $r$. Forward interactions can mix them into a multicomponent liquid. Its predicted $c=n$ requires all $n$ channels to remain gapless. The two counts grow together with an offset of one because the head occupies one site per cell.

**What entanglement would measure.** Let $p_r$ be the probabilities of the origins in a superposition. When the interval $A$ and its complement each contain a full period of internal boundary bonds, both sides can distinguish $r$ exactly in the frozen model. Tracing out the complement removes the coherences, and the remaining blocks have orthogonal supports. With natural logarithms,

$$
S(A)=-\sum_r p_r\log p_r+\sum_r p_r S_r(A).
$$

For a long interval of length $\ell$ in the infinite chain, $S_r(A)=(c_r/3)\log(\ell/a)+O(1)$, with microscopic spacing $a$. Translation gives the same $c_r$ in each sector. At fixed $n$, an equal-weight superposition adds exactly $\log(n+1)$ to the **mean sector entropy**. For $n=9$ the prediction is a slope of $9/3=3$ against $\log\ell$ in either a pure translated vacuum or the equal-weight state. The latter adds $\log 10$ to the mean. [Calabrese and Cardy on interval entropy](https://arxiv.org/abs/hep-th/0405152)

**[Proved at band level, conditional in the microscopic infrared]** The original nine-state schedule has finite certificates at $n=9,10,11,12,14,16,20$. A modified nine-state Hamiltonian has a leading-band proof for every finite $n$ and, under its small-coupling hypotheses, an exact ground-sector selection result on compatible rings. Matching the microscopic interacting chain to the gapless theory at all scales remains open. The original ten-state mobile proposal adds a physical vacancy and predicts a further density mode, giving $c=n+1$ under its own assumptions about mobile holes and sector selection. [Original certificates](../markerless_d9_d10/README.md) · [Modified all-$n$ construction](../markerless_all_n_20261118/README.md) · [Compatible-ring theorem](../markerless_uniform_matching_20261118/DEFECTS.md) · [Mobile model and assumptions](../collaborator_notes/unbounded_c/notes_unbounded_c.tex#L268)

## Does the qubit candidate with central charge two have one vacuum?

**[Numerical and conditional]** At hopping phase $1.53$, the collaborators propose that particles populate both momentum valleys in a single two-component Luttinger liquid. Its total-density and relative-density fluctuations supply the two bosons. If that liquid is the full bulk theory, it has one vacuum. The collaborators’ open-chain entropy estimate was $1.95$ from $L=256$ to $512$ at their field. Full microscopic diagonalization gave one lowest state in **all 22 spectra** on periodic rings with $L=6,\ldots,16$, at both that field and the nearby field targeting density $3/16$. The latter has a separate check of the proposed locking instability. The finite rings and the measured entropy slopes leave thermodynamic uniqueness open. [Collaborators’ theory and entropy data](../collaborator_notes/qubit_c2/notes_qubit_c2.pdf) · [Complete ring spectra and field values](../qubit_vacua_20261207/README.md) · [Locking check and its field range](../quartet_lock_bound_20261125/README.md)

Two nearby cases illustrate how to read a doublet. At the symmetric reference phase $\pi/2$, locking the staggered pair field would give two translation-related signs and gap the charge mode. At the distinct four-term point $\delta=3/16,\ h=1.783$, rings of lengths $8,10,12$ have ground-state multiplicities $1,2,1$. An antiunitary symmetry relates the ten-site momenta $\pm2\pi/5$. Period doubling would instead give a momentum separation of $\pi$. [Pair-field analysis](../collaborator_notes/qubit_c2/notes_qubit_c2.tex#L197) · [Four-term spectra and symmetry](../qubit_vacua_20261207/README.md#relation-to-the-collaborators-other-results)

## From critical Ising to a candidate with two vacua and central charge one

Take one qubit per site and vary $s$ from zero to one in the Hermitian, uniform nearest-neighbour Hamiltonian

$$
H(s)=\sum_j\left[
 Z_jZ_{j+1}-(1-s)X_j+
 s\left(\tfrac9{16}X_jY_{j+1}+\tfrac7{16}Y_jX_{j+1}-1.755Z_j\right)
\right].
$$

**[Exact start, numerical path]** At $s=0$ this is critical antiferromagnetic Ising with $c=1/2$. For small positive $s$ the leading Ising mass has the Néel-ordered sign. At $s=1/2$ the splitting between the momentum-$0$ and momentum-$\pi$ states falls from $0.007780$ at $L=8$ to $0.000161$ at $L=16$, while the next excitation stays above $1.14$ relative to the ground energy. This supports an intervening gapped Néel phase. A later gap closing would be needed on this path. The continuum $c$-theorem separately rules out a direct unitary relativistic renormalization-group flow from pure Ising to $c=1$. [Ising perturbation and ring data](../qubit_chiral_unpinned_20261207/ISING_PATH.md) · [Entropic $c$-theorem](https://arxiv.org/abs/cond-mat/0610375)

**[Numerical endpoint]** At $s=1$, the proposed order is $m_\kappa=L^{-1}\sum_j(-1)^j\langle\kappa_j\rangle$, where $\kappa_j=X_jY_{j+2}-Y_jX_{j+2}$. Translation reverses its sign. A nonzero thermodynamic value would therefore imply at least two pure vacua. The order probe spans two bonds, while the Hamiltonian acts on neighbours. The available measurements probe different size and entanglement scales.

| Measurement | Result at the same bulk couplings |
| --- | --- |
| Collaborators’ infinite chain, prepared in one chirality branch | At bond dimension 200, $\lvert m_\kappa\rvert=0.15281$. Fits of $6\,dS/d\log\xi$ on the last three or four bond dimensions give $1.085$ and $1.093$. |
| Unpinned open chains, bond dimension 128 | For $q_j=(-1)^j(\kappa_j-\kappa_{j+1})/2$, the centred correlations $\langle q_iq_{i+L/2}\rangle$ were $0.01984,0.01644,0.01611$ at $L=48,64,80$. The corresponding successive-size entropy estimates of $c$ were $3.06$ and $2.60$. |
| Same-sign chirality fields on the two open ends | At $L=64$ and bond dimension 96, increasing the end field from $0.10$ to $0.25$ changed the even-parity central $\langle q_i\rangle$ from $+0.0291$ to $-0.0107$. Both trials exceeded their final-sweep entropy tolerance. |

The positive correlations extend to 40 sites. Their thermodynamic limit, the asymptotic entropy slope in a selected vacuum, and an exact count of two vacua remain unresolved. On periodic rings of 18, 20 and 22 sites, the two ground momenta are $\pm4\pi/L$. The chirality operator probes a separate level displaced by $\pi$ in momentum. [Periodic spectra, order matrix elements and analytic restrictions](../qubit_strict_doubling_20261207/README.md) · [Infinite-chain measurements](../d2_xy_yx_chirality_imps_20261118/tables/target_ladders.txt#L425) · [Entropy fit ranges](../qubit_chirality_field_diagram_20261118/LADDER_AUDIT.md) · [Unpinned chain data and entropy estimator](../qubit_chiral_unpinned_20261207/README.md#higher-bond-dimension-check) · [Boundary-field profiles](../qubit_chiral_unpinned_20261207/boundary/README.md)

## A qubit liquid with two vacua and hopping over two sites

**[Read]** The hard-core boson chain of Ghosh and Yarlagadda has physical $d=2$ and Hamiltonian

$$
H=-t_2\sum_j(b^\dagger_j b_{j+2}+\mathrm{h.c.})+V\sum_j n_jn_{j+1}.
$$

At quarter filling, their phase diagram puts $V=5t_2>0$ in the phase where all particles choose one sublattice. The occupied sublattice is exactly a half-filled XX chain, with two Fermi points and $c=1$. The staggered density is $+1/4$ in one vacuum and $-1/4$ in its translate. Each sublattice particle number is conserved, so the two minimizing sectors are exactly degenerate even on compatible finite rings. The two vacua carry a direct sum of two XX spectra. The hop from $j$ to $j+2$ makes this a range-two example. If only the starting bond must be nearest-neighbour, a linear interpolation from the critical Ising Hamiltonian to this model supplies the two endpoints. [Ghosh and Yarlagadda, Figs. 1–2 and Sec. VI](https://arxiv.org/pdf/1304.3007) · [Strong-repulsion derivation and related soluble examples](../qubit_chiral_unpinned_20261207/ISING_PATH.md#an-established-example-with-hopping-over-two-sites)

## Reproducing the comparisons

The phase-$1.53$ ring check takes about a minute on one CPU thread with NumPy and SciPy. The interpolation spectra take about 22 seconds under the same conditions. The two open-chain analyses read the committed cluster measurements and reproduce the quoted correlations, pin responses and slopes in seconds with standard Python. Run from the repository root.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -m contrib.qubit_vacua_20261207.check_rings
python3 -m contrib.qubit_chiral_unpinned_20261207.path_rings
python3 contrib/qubit_chiral_unpinned_20261207/analyze_extension.py
python3 contrib/qubit_chiral_unpinned_20261207/boundary/analyze.py
~~~

OpenAI Codex (GPT-6) prepared this synthesis from the collaborators’ two write-ups and the linked calculations. The numerical studies record the physical operators, solver checks, convergence limits and underlying data. [Qubit write-up](../collaborator_notes/qubit_c2/notes_qubit_c2.pdf) · [Soliton-lattice write-up](../collaborator_notes/unbounded_c/notes_unbounded_c.pdf)
