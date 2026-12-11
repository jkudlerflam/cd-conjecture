# constructions_wires: decoupling, blockade and coupled-wire routes to c > 3 at d = 4

Status: final for this round (Claude Opus 5.5, 2026-12-11, for Sal Pace). Nothing here has had human review. The
adversarial review ([adversary/ATTACK.md](../adversary/ATTACK.md)) has been applied; edits are marked
(corrected after adversary, see adversary/ATTACK.md).
The site is one microscopic 4-state site: no markers, vacancies or blocking. c means the Virasoro central charge of the
assumed unitary compact IR CFT. Tags: [proved], [numerical], [heuristic], [read] (file or paper opened),
[recalled].

## Verdict

No d = 4 nearest-neighbour (NN) point with c > 3 came out of this angle, except the trivial composition of two
copies of the project's d = 2 candidate (claim W1). That composition works only if the d = 2 candidate holds, and
it gives nothing new beyond the d = 2 question. Decoupled wires cannot make c grow at fixed d = 4. The three
concrete c = 3 neighbourhoods I checked all stay at c = 3:

* the Sp(4) line, including its integrable point;
* a blockade/hard-core three-flavour gas;
* the soft end of the Sp(4) line next to the SU(4) ferromagnet, where a c ≈ 4.3 reading turned out to be an artefact.

| # | Claim | Tag |
|---|---|---|
| W1 | Composition. If NN chains on C^{d1} and C^{d2} have central charges c1 and c2, the bond h1⊗1 + 1⊗h2 on C^{d1 d2} is NN with c = c1 + c2. At d = 4, two copies of the d = 2 four-term chain therefore give **c ≈ 2 × 1.97 ≈ 3.9 > 3**. The bond is written out below. | composition [proved]; leg value [read] from `contrib/d2_xy_yx_chirality_imps_20261118` (iDMRG 1.973 ± 0.010), [numerical] there |
| W2 | Decoupled wires cannot give growth at fixed d. A tensor-product site at d = 4 has at most two nontrivial factors (2 × 2). Exact decoupling therefore gives c ≤ c_A + c_B, two qubit chains, with no tunable number of wires. Exact decoupling also occurs with **crossed** factors: h = h_1(A_j, B_{j+1}) + h_2(B_j, A_{j+1}) splits into the wires A_0B_1A_2… and B_0A_1B_2…, each a **period-2 (dimerised) d = 2 NN chain** (on odd rings they join into one wire of length 2L). So c > 3 at d = 4 is implied by c > 3/2 for a period-2 d = 2 NN chain, a strictly larger class than the translation-invariant d = 2 question; still only two wires (corrected after adversary, see adversary/ATTACK.md). Effective decoupling (period-m sublattices, emergent wires on a classical face) runs into the order-counting statement D of `../../d4_nn_unbounded_20261211/nogo/README.md` and is not a new route. | exact decoupling [proved] (zigzag spectrum checked to 5e−14 by the adversary); effective decoupling [heuristic] |
| W3 | **Sp(4) line** h(φ) = −(cos φ P_0 + sin φ P_2), with J_0 < J_2. Equivalently h ∝ P + λK, λ = (sin φ − cos φ)/(2 sin φ). The line reads **c = 3, not 2**, from SU(4) (λ = 0) through the integrable sp(4) point λ = 1/3 (tan φ = 3) to at least λ = 1. The SURVEY §1.1 tension is resolved in favour of c = 3: Martins' c = 2 is not reproduced. The Casimir amplitude cannot distinguish c = 2 from c = 3 at Martins' velocities (π and π/3 in units of P + K/3): 1 + 1 and ½ (at π) + 5/2 (at π/3) both give Σ c_i v_i = 4π/3, so Martins' c = 2 is a different sector assignment, not a different Hamiltonian. The five-Majorana Sp(4)_1 sector is slow (v = π/3), the singlet fast (v = π). Adversary ring ED (velocity-free ring entanglement, L = 8, 12): c = 3.05 (SU(4)), 3.00 (λ = 1/3), 3.01 (λ = 1) (corrected after adversary, see adversary/ATTACK.md). | [numerical]: iDMRG finite-entanglement scaling (FES), χ ≤ 192; ring ED by the adversary [checked] |
| W4 | On the Sp(4) line, the naive Casimir c rises from 3.2 to 10.7 as φ goes from π/4 to 0.8π. This is an artefact. Its velocity comes from the lowest k = 2π/L level, and that velocity falls from 0.55 to 0.10 while the entanglement c stays at 3. Do not use single-velocity Casimir c on this line. | [numerical] |
| W5 | Past about φ ≈ 0.85π the ring ground state is no longer a singlet (L = 8, φ = 0.9π: S(S+1) = 41). The FES reading c ≈ 4.3 there (χ ≤ 128, charge-neutral sector) is not a CFT reading. This matches the ferromagnetic/Dicke artefact region of `contrib/tci_target_d4`. | [numerical] |
| W6 | **Blockade/hard-core gas**: vacancy plus three hard-core fermion flavours, density 3/4. The coded bond (t = J = 1, V = 0) is −Π_graded + \|00⟩⟨00\| (a unit holon–holon repulsion), **not** the supersymmetric/integrable SU(3\|1) point (corrected after adversary, see adversary/ATTACK.md). It reads **c ≈ 3** (FES slopes 3.3, 2.9, 3.2, 3.4), i.e. charge (1) + SU(3)_1 (2). Counting [heuristic]: a hard-core gas of n_f ≤ d − 1 flavours with one Fermi pair per flavour has c ≤ 1 + (n_f − 1) = d − 1. Blockade gases therefore saturate the bound but do not exceed it. | [numerical] / [heuristic] |
| W7 | RSOS/anyon (A-series) chains and Rydberg blockade chains give c < 1 per constrained chain. With a NN bond, the d = 2 Rydberg chain Ω X − Δ n + V n n is the Ising chain in a longitudinal field, critical only with c = 1/2. A d = 4 site holds one constrained 4-letter chain or two constrained qubit legs. Coupling constrained chains inside one site therefore cannot exceed c = 3 unless a single leg already has c > 3/2, which brings us back to W1. | Rydberg mapping [proved]; the rest [heuristic] |

Not done (honest negatives): no numerics at the Kugel–Khomskii II/IV/V tricritical point. The survey's source
[read in lit/SURVEY.md] says the orbital velocity vanishes there, so it is not a CFT. I did not scan multi-species
Rydberg chains, and I did not test the multi-valley three-flavour proposal (§4).

## Best candidate: the doubled d = 2 chain (W1)

Site = qubit A ⊗ qubit B, s ∈ {A, B}:

    H = Σ_j Σ_{s=A,B} [ (19/32) X_{s,j} Y_{s,j+1} + (13/32) Y_{s,j} X_{s,j+1} + Z_{s,j} Z_{s,j+1} − 1.783 Z_{s,j} ]

This is a = (1+δ)/2, b = (1−δ)/2 with δ = 3/16 and h = 1.783. It has six two-site Pauli strings, two fields and
three independent real couplings, the same as the leg. Ratios are a : b : 1 : h = 0.59 : 0.41 : 1 : 1.78. Then
c = 2 c_leg [proved, the CFT is a tensor product]. With c_leg ≈ 1.97 [read; iDMRG χ ≤ 320 and open chains
L ≤ 384 there], c ≈ 3.9. `doubled_d2.py check` verifies the literal 16 × 16 bond: it is Hermitian with 48 nonzeros,
and an open L = 3 check gives E0(d=4) = 2 E0(d=2) to 1e-15.

Most serious objection. The doubled chain contains no information beyond the d = 2 candidate. It is exactly as good
as that candidate, which is tuned into a narrow wedge (Δh ≈ 0.008 at δ = 3/16) and whose c ≈ 2 is "numerical, not
asymptotic". A charge-four (quartet) term may lock one mode beyond the accessible sizes; see
`contrib/quartet_lock_bound_20261125`. Any d = 2 chain with c > 3/2 gives a d = 4 chain with c > 3 by doubling, and any period-2 d = 2 NN chain with
c > 3/2 gives one by zigzag decoupling (W2), so at d = 4 the question "c > 3?" is at most as hard as "c > 3/2 for a
period-2 d = 2 NN chain" (corrected after adversary, see adversary/ATTACK.md). I did not reproduce the leg's c ≈ 2 myself. A
naive complex iDMRG run fell into a nearly product state at χ = 32, as the leg's authors warn: their method pins the
chirality first. A generic inter-leg perturbation is irrelevant to the question, because the conjecture concerns
one fixed bond.

## 1. Sp(4) line (W3 to W5)

h(φ) = −(cos φ P_0 + sin φ P_2) on spin 3/2. Using P = P_3 + P_1 − P_2 − P_0 and K = 4P_0 with PK = −K [own,
checked], h = (sin φ/2)(P + λK) + const with λ = (sin φ − cos φ)/(2 sin φ). The tci_target_d4 angle θ (circle
cos θ P_5 + sin θ P_10) is θ = atan2(cos φ, cos φ − sin φ). λ ↔ 1/λ is not a symmetry: I checked it on a ring of
L = 4 and it fails.

| φ/π | λ | θ_tci/π | Casimir c (8,12), naive v | v(12) | x at Δk = π/2, π (L=12) | FES c, consecutive χ pairs (S vs ln ξ) | FES c from dS/d ln χ |
|---|---|---|---|---|---|---|---|
| 0.25 (SU(4)) | 0 | 0.50 | 3.18 | 0.552 | 0.75, 0.90 | 2.90, 3.04 (χ 32–128) | 3.1 (64→128) |
| 0.3976 (integrable) | 1/3 | 0.85 | 4.18 | 0.500 | 0.94, 0.87 | 2.35, 2.92, **3.01** | 3.44, 2.74, 2.81 |
| 0.50 (pure −P_2) | 1/2 | 1.00 | 4.97 | 0.424 | 1.10, 0.85 | 2.56, 3.33, 2.73 | 3.18, 3.17, 2.69 |
| 0.60 | 0.66 | 1.08 | 5.92 | 0.324 | 1.27, 0.84 | 2.73, 3.57, 2.85 | 3.57, 3.18, 2.82 |
| 0.75 | 1 | 1.15 | – | – | – | 1.82, 3.81, 2.57 | 1.6, 3.32, 2.85 |
| 0.80 | 1.19 | 1.17 | 10.7 | 0.098 | 1.63, 0.77 | – | – |
| 0.90 | 2.04 | 1.21 | – | – | ground state not a singlet | 4.44, 4.31 (χ ≤ 128) | artefact (W5) |

FES pairs are χ = 32→64, 64→128 and 128→192 unless noted. The SU(4)_1 calibration in the same code reads 2.90 and
3.04, so the scatter is about ±0.3. The large-χ values sit at 2.7 to 3.0 everywhere in the singlet region. Two
details deserve care. First, the xi in the FES fits is the TeNPy charge-neutral transfer-matrix length; its scaling
exponent is the same as the true length's. Second, the iDMRG runs are confined to the Sp(4)-Cartan-neutral sector;
`sp4_allQ.py` checks that the L = 8 ring ground state is an SU(2) singlet for φ ≤ 0.8π.
`contrib/tci_target_d4` [read] found c_half(8→12) = 2.98 at θ = π and a c = 3 phase over 0.43π < θ < 1.1π with a
better velocity estimator, which agrees.

Reading [heuristic]. Sp(4) = Spin(5) ⊂ SO(6) splits the six Majoranas of SU(4)_1 = SO(6)_1 as 5 + 1. The
Sp(4)-invariant marginal current–current coupling separates the two velocities. The singlet Majorana mass sits in
the x = 1 (6,6) multiplet at lattice momentum π, so translation forbids it. So c = 3 = 5/2 + 1/2 is protected along
the line, and no channel can open. (corrected after adversary, see adversary/ATTACK.md): the five-Majorana Sp(4)_1 sector is **slow** (v = π/3 at the integrable
point, units of P + K/3) and the singlet Majorana **fast** (v = π); the earlier sentence "consistent with the singlet
going slow" had this the wrong way round. I did not identify the levels.

Martins tension (corrected after adversary, see adversary/ATTACK.md). The Bethe-ansatz velocities π and π/3 fix only the Casimir amplitude A = Σ c_i v_i.
A = 4π/3 comes both from (c = 1 at π) + (c = 1 at π/3) [Martins' assignment] and from (c = 1/2 at π) + (c = 5/2 at π/3)
[this README]; both give naive single-velocity c = 4. So the Casimir amplitude cannot distinguish c = 2 from c = 3 at
these velocities, and Martins' c = 2 is a different sector assignment, not a different Hamiltonian or sign. Our data
agree: v(12) = 0.500 here equals 1.054 in P + K/3 units (π/3 = 1.047), and A from the naive c = 4.18 is 4.41, equal to
the adversary's two-size fit. The FES scatter (±0.3) cannot separate 3 from 5/2; the adversary's velocity-free ring
entanglement (`../adversary/ring_ed.py`, own Lanczos, U(1) sector) excludes 5/2 at these sizes, weakly:

| λ | S(4), L = 8 | S(6), L = 12 | c = 3ΔS/ln 1.5 |
|---|---|---|---|
| 0 (SU(4)) | 2.5055 | 2.9182 | 3.05 |
| 1/3 (integrable) | 2.5538 | 2.9594 | 3.00 |
| 1 | 2.7156 | 3.1219 | 3.01 |

c = 2 would need ΔS ≈ 0.27; observed 0.41. Small sizes: a slow crossover is not excluded by this alone [numerical]. The other sign of the integrable bond (φ = 1.3976π) is
frustration-free and ferromagnetic, with E0 = 0 exactly, degenerate levels and v ∝ 1/L (0.28 → 0.17 from L = 4 to
8). It is not a CFT [numerical, `sp4_ed.py 1.397584 4 8`].

## 2. Composition and decoupled wires (W1, W2)

Proof of the composition. H = H_A ⊗ 1 + 1 ⊗ H_B on (C^{d1} ⊗ C^{d2})^{⊗L} with NN H_A and H_B is NN on the product
site. Spectrum, ground state and every correlator factorise, and the IR CFT is the tensor product, with
c = c_A + c_B and independent velocities. ∎ At d = 4 the only nontrivial factorisation is 2 × 2. Latorre–Sierra's
superadditivity remark [read in SURVEY §2] is the statement that d − 1 is compatible with this; any d = 2 chain with
c > 3/2 breaks it. A parameter-controlled number of exact wires would need d ≥ 2^m, so it cannot grow at fixed d. Crossed (zigzag)
decoupling h = h_1(A_j, B_{j+1}) + h_2(B_j, A_{j+1}) also gives exactly two wires, each a period-2 d = 2 NN chain with
alternating bonds h_1, h_2 (`../adversary/misc_checks.py`); direct-sum (sector) decoupling gives nothing new, since the
ground state lies in one sector (corrected after adversary, see adversary/ATTACK.md).
Effective wires (sublattice decoupling at special ratios, period-m patterns on a classical face) require the
inter-wire couplings to vanish to growing perturbative order. That is the range-growth statement D of the nogo
README, with label velocities that are power-law small; I found nothing that evades it.

## 3. Blockade and constrained spaces (W6, W7)

`tj3.py`: site {0, 1, 2, 3} = vacancy plus three hard-core fermion flavours,
h = −t Σ_a(|a0⟩⟨0a| + h.c.) + J Σ_{a,b}|ba⟩⟨ab| + V Σ_{a,b} n_a n_b. At t = J = 1, V = 0 this is
−Π_graded + |00⟩⟨00| = −Π_graded + n^h_j n^h_{j+1}, i.e. the graded permutation plus a unit holon–holon repulsion
(corrected after adversary, see adversary/ATTACK.md). It is therefore **not** the supersymmetric/integrable SU(3|1) (Sutherland/Schlottmann) point, which would
need an extra −|00⟩⟨00|; the run below was not redone there. A NN hop of a single-orbital fermion needs no
Jordan–Wigner string, so on open or infinite chains the bond is the fermion model. iDMRG with U(1)^3 flavour
charges at density 3/4 (cell 1,2,3,0) gives S vs ln ξ slopes 3.28, 2.87, 3.23, 3.39 (χ = 32→64→128→192→256), so c ≈ 3 within the ±0.3 FES scatter of the SU(4) calibration (a slight upward drift, not resolved),
the expected 1 + 2. This is a second c = 3 realisation outside the SU(4)_1 basin at generic filling (U(1) × SU(3)_1)
and is again exactly d − 1.

## 4. A proposal I did not test (multi-valley flavours)

The d = 2 candidate gets c = 2 from one species with two band valleys: a direct hop tuned down to the size of a
second-order next-nearest-neighbour hop generated by pairing across a blockade. At d = 4 the same mechanism applied
species-diagonally needs Δ Σ_a(|aa⟩⟨00| + h.c.), which conserves each flavour parity. With three flavours, each
having two valleys, it could carry up to 6 Fermi pairs, so up to c = 6 by mode counting [heuristic]. The obstacles
are serious. Flavours cannot pass each other without an exchange term, and with only pair-blockaded adjacency the
exchange is suppressed, which gives a spin-incoherent liquid that is not a CFT. Inter-valley and inter-flavour
backscattering generically gaps channels, as in the C1S0 phases of two-band ladders. The tuning would have to be
done separately per flavour. This is the only route I found that might give c > 3 without inheriting the d = 2
claim, and it inherits all of the d = 2 candidate's locking issues.

## Scripts (run from this folder; numba needed for the sibling ED, `pip install numba`)

| file | what | runtime (4 cores shared) |
|---|---|---|
| `common.py` | imports `../../d4_nn_unbounded_20261211/numerics/tools/{ed,dmrg}.py`; spin-3/2 projectors, swap, charge check, Casimir | – |
| `sp4_ed.py PHI L...` | ring ED in the Q = (0,0) Sp(4)-Cartan sector; at L = 12 only k ∈ {0, 1, 2, 3, 5, 6} | L = 12: about 5 to 10 min per φ |
| `run_sp4.sh`, `sp4_summary.py` | φ scan to `data/sp4_*.json`, and the table | about 35 min |
| `fes_run.py MODEL P CELL χ...` | iDMRG FES (models sp4, tj3); patches the charged bond split with elementary-matrix terms | χ ≤ 192: 20 to 40 min per point |
| `run_sp4_fes.sh`, `fes_summary.py` | FES on the Sp(4) line, to `data/fes_*.json` | – |
| `sp4_allQ.py` | L = 8 ground state across all charge sectors, and its total spin | about 20 s per φ |
| `obc_dmrg.py` | open-chain DMRG with a period-4 entanglement fit; abandoned (L = 24 SU(4) reads 2.2, too short) | 3.5 min at L = 24, χ = 200 |
| `tj3.py` | three-flavour hard-core gas bond (at t = J = 1, V = 0: −Π_graded + \|00⟩⟨00\|, not the SU(3\|1) point) | – |
| `doubled_d2.py check` | literal doubled d = 2 bond and additivity check | < 1 s |

Data: `data/` (under 100 kB). The SU(4) FES reference (χ = 32, 64, 128: S = 1.644, 1.861, 2.094;
ξ = 4.42, 6.93, 10.98) was run interactively and is recorded here.
