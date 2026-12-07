# Vacuum multiplicity for the phase-1.53 qubit candidate

## Claim and status

**[Numerical]** Both large-blockade fields studied below give a single ground
state on every periodic ring of length $L=6,7,\ldots,16$. The calculation
uses the full spin Hilbert space at each length. The thermodynamic vacuum
multiplicity of the microscopic chain remains open.

**[Conditional]** If the complete bulk theory is the single two-component
Luttinger liquid proposed in the qubit write-up, it has one vacuum and total
Virasoro central charge two. Both valleys are occupied in the same liquid.
In a connected compact two-boson theory with positive stiffnesses, only the
state with zero charges, zero windings and no oscillators has scaling
dimension zero in the untwisted sector. An additional discrete ordered sector
would give multiple copies of that spectrum. The entropy slope in one copy
would still measure two. [Collaborators' qubit note, §§3 and 5](../collaborator_notes/qubit_c2/notes_qubit_c2.pdf)

## Periodic spin chains

In Pauli normalization the Hermitian, one-site translation-invariant
nearest-neighbour Hamiltonian on physical qubits is

$$
H=\sum_j[J_xX_jX_{j+1}+J_yY_jY_{j+1}
+D(X_jY_{j+1}-Y_jX_{j+1})+10Z_jZ_{j+1}+h_z Z_j].
$$

With $w=e^{1.53i}/80$, the couplings are $J_x=(1+\Re w)/2$,
$J_y=(-1+\Re w)/2$, and $D=\Im w/2$. The collaborator's field
(`p153c`) is $-19.97589125$. The field used for the nominal density
$3/16$ (`p153_n316`) is $-19.97598879265652$. Each field is held fixed
as $L$ changes. Every lattice momentum and both down-spin parities enter the energy
comparison. [Bond convention](../../codex/work_C190/PROOF.md) · [Tuned field](../../codex/work_C190/typhon_out/outA/tune/p153_n316.json)

The table gives the smallest excitation energy $E_1-E_0$, counting states
with multiplicity, in units $J_x-J_y=1$. The two right columns give the
ground momentum index $m$ where translation has eigenvalue
$\exp(2\pi i m/L)$.

| $L$ | Gap, collaborator's field | Gap, tuned field | $m$, collaborator's field | $m$, tuned field |
|---:|---:|---:|---:|---:|
| 6 | 0.000784177 | 0.000977555 | 0 | 0 |
| 7 | 0.000598211 | 0.000403524 | 6 | 6 |
| 8 | 0.000778581 | 0.000971118 | 0 | 0 |
| 9 | 0.000159885 | 0.000546627 | 4 | 4 |
| 10 | 0.000475369 | 0.000964367 | 0 | 0 |
| 11 | 0.000689876 | 0.001077866 | 5 | 5 |
| 12 | 0.001345354 | 0.000377562 | 3 | 3 |
| 13 | 0.000664506 | 0.000861272 | 6 | 6 |
| 14 | 0.000292448 | 0.000288162 | 4 | 6 |
| 15 | 0.000527121 | 0.000185929 | 0 | 0 |
| 16 | 0.000047802 | 0.000341113 | 14 | 7 |

At $L=16$ the lowest state with momentum displaced by $\pi$ from the ground
state costs 0.00293556 at the collaborator's field and 0.00099637 at the
tuned field. In each case another excitation lies closer to the ground state.

An eigenstate can have nonzero momentum and translation-invariant local
expectations. A sequence of finite rings with a single lowest eigenvector
also allows spontaneous translation symmetry breaking in the infinite
chain. For example, a putative period-two pair of pure phases could give
finite-ring eigenvectors separated in momentum by $\pi$, whose splitting
vanishes faster than the ordinary conformal level spacing. An order
parameter distinguishing the two pure phases would retain a nonzero bulk
value when an infinitesimal selecting field is removed after the
thermodynamic limit.

## Relation to the collaborators' other results

- For `p153c`, the open-chain study compares both parities. The lower branch
  is odd at $L=256$ and even at $L=512$. Those ends explicitly break
  translation. The later charge-four locking test supports the unlocked liquid
  at the $3/16$ field under its infrared assumptions. Its authors explicitly
  exclude `p153c` from that test. [Open-chain sector comparison](../../codex/work_C195/typhon_out/analyze195.txt) · [Locking calculation and scope](../quartet_lock_bound_20261125/README.md)
- On the symmetric $\varphi=\pi/2$ reference line, the inter-valley pair
  carries momentum $\pi$. In the proposed field theory a relevant quartet
  can pin the pair phase. The two signs of the staggered pair amplitude
  would then be exchanged by a one-site translation, and the charge mode
  would acquire a gap. The write-ups identify this as a possible long-distance
  fate of a chain that reads $c\simeq2$ at accessible lengths.
  [Qubit note, §6](../collaborator_notes/qubit_c2/notes_qubit_c2.pdf)
- At the separate four-term point $\delta=3/16, h=1.783$, the
  collaborators found one finite-ring ground state at $L=8$, two at
  $L=10$, and one at $L=12$. The $L=10$ states have even parity and
  momenta $\pm2\pi/5$. An antiunitary symmetry relates those two momenta.
  The staggered-chirality ordering line was estimated at $h\simeq1.7875$
  for this $\delta$. [Finite-ring table](../qubit_ir_cft_team_20261123/evidence/EVIDENCE.md) · [Symmetry action](../qubit_ir_cft_team_20261123/theory/THEORY.md) · [Chirality phase diagram](../d2_xy_yx_chirality_imps_20261118/README.md)
- For comparison, if a pure bulk vacuum has primitive period $p$, its
  translation orbit contains $p$ distinct vacua. The frozen nine-state
  construction realizes this multiplicity in the selected cell sector
  with $p=n+1$. The proposed gapless modes occur within each translated
  sector. [Collaborators' soliton-lattice note, §6.2](../collaborator_notes/unbounded_c/notes_unbounded_c.pdf)

## Checks and reproduction

OpenAI Codex (GPT-6) used the repository's [momentum and parity block
builder](../d2_central_charge_20261110/spectrum.py) and a dense Hermitian
eigensolver for the two lowest eigenvalues per block. The block dimensions
sum to $2^L$. The largest low-eigenpair residual was below
$4\times10^{-12}$. An [independent full-basis Pauli
assembly](../d2_dmrg_priority_20261109/check_ed.py) reproduces both lowest
energies at $L=7,8$ to $10^{-11}$ and gives the same ground-state parity
and momentum. A further check reproduces the reported four-term ground
energies and all ground-state labels on its three rings. There was no
independent human review. No thermodynamic extrapolation was made.

From the repository root, run the following with NumPy and SciPy. It takes
about one minute on one CPU thread and prints the table, the parity, the
residuals, and the lowest gap to momentum $k+\pi$ on even rings.

```sh
python3 -m contrib.qubit_vacua_20261207.check_rings
```
