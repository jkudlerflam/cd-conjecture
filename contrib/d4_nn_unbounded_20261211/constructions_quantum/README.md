# Quantum degenerate starting points at d = 4 (constructions_quantum)

Status: FINAL (2026-12-11). Claude Opus 5.5 for Sal Pace, 2026-12-11. Nothing here has had human review.

Tags: [proved] = argument given here; [numerical] = finite-size computation with the script named;
[heuristic] = physical reasoning, not controlled.

## 1. Two-leg ladder of resonant rank-one qubit parents (requirement 2 met, a new obstruction found)

**Idea.** A d=4 site is a rung of two qubits (A, B). The period-m rank-one qubit parents
([PARENT_THEOREMS.md](../../qubit_resonance_hierarchy_20261116/PARENT_THEOREMS.md)) give dilute particles that hop by m
sites at leading order, so the residue x mod m is a protected label, but on one leg a hop cannot pass another particle
and the residue word is frozen (requirement 2 of [NN.md](../../qubit_fixed_range_compiler_20261210/NN.md)). Put one
parent on each leg and add a rung hop at the order of the leg dynamics:

h = P_A(x,x+1) + P_B(x,x+1) + ½[o(x) + o(x+1)],  P = |ψ⟩⟨ψ|, ψ = q r²|00⟩ − r|01⟩ + r|10⟩ + |11⟩,
o = r⁶ [τ(σ⁺_A σ⁻_B + h.c.) − μ(n_A + n_B) + W n_A n_B],   q = q_m = tan²(π/m).

Literal bond: [candidates/quantum_residue_ladder.py](../candidates/quantum_residue_ladder.py) (checked against an
independent 2L-qubit construction to 2e-14).

**1a. Leading model [proved + numerical].** For q = 1 (m = 4) the legs' leading dynamics is at order r⁶
(H_leg = K₄ + 2N of [DERIVATION.md](../../qubit_resonant_liquids_20261116/DERIVATION.md)). The legs are decoupled
except for o, which is itself O(r⁶), and the order-r⁶ chemical terms are equal on both legs, so the leading ladder
model is H_A + H_B + τ PRP − μN with R the compressed rung hop. Check (`micro_check2.py`, L = 8 rungs, all 169 levels
of the leading manifold, legs diagonalized exactly): max |E/r⁶ − E_eff| = 0.532, 0.269, 0.135 at r = 0.12, 0.06,
0.03, i.e. exact at leading order with an O(r⁷) correction (the leg-only check, `micro_check.py`, converges as r²).
Residue content (n₀, …, n_{m−1}) summed over both legs is conserved by the leading model.

**1b. Exchange at leading order [proved].** Two particles of different residues on leg A at x < y: the left one hops
to leg B (τ), hops past y on leg B by steps of m, and returns (τ). All moves are at order r⁶, so residue order is not
conserved and colour exchange is at the same order as motion. This is exactly what single-leg parents cannot do.

**1c. The labels demix [numerical].** Ground energies of the leading ladder model by residue content
(`scan_content.py`, units of the r⁶ coefficient, μ = 0):

| L (rungs) | N | τ | single residue | two residues | one of each |
|---|---|---|---|---|---|
| 64 | 2 | 1 | −1.969 | −1.914 (Δres 1), −1.905 (Δres 2) | – |
| 32 | 4 | 3 | −11.065 | −9.704 (2,2 adjacent), −9.216 (2,2 opposite) | −6.794 |
| 40 | 4 | 3 | −11.323 | −10.548 | −8.876 |

Single-residue sectors are always lowest, by a wide margin. Adding a same-residue repulsion λD_m on each leg up to
λ = 4 (twice the exact threshold attraction) does not change the order at L = 32, N = 4 (`scan_lam.py`). Giving all
particles fermionic mutual statistics (Jordan–Wigner signs in snake order, both boundary conditions; `scan_ferm.py`)
changes energies by less than 5% and does not change the order. Contact cross-leg terms only help by binding
residue-adjacent pairs into molecules (`scan_W.py`), which is not a multi-colour liquid.

**Reason [heuristic, supported by 1c].** On each leg the exact parent kernel contains only single-residue states
(proved in the resonant-liquids work): unlike residues on one leg have larger minimal gaps (5, 6, 7 vs 4 for m = 4)
and positive potentials, like residues sit at the ferromagnetic threshold. On the ladder unlike particles can pass,
but passing costs the rung energy, so the unlike channel keeps a larger effective scattering length. In the dilute
limit any 1D multi-component gas becomes impenetrable, label energies split at order ρ⁴·Δa and exchange is also of
order ρ⁴; with Δa = a_unlike − a_like > 0 the label chain is a ferromagnetic-Ising-like chain and phase separates.
Fermionic statistics do not rescue it at these parameters.

**Why the statistics cannot be changed anyway [proved].** A qubit rank-one parent ψ with a definite Z₂ parity is
either even, ψ = a|00⟩ + b|11⟩ (transfer map z ↦ c/z, period ≤ 2), or odd, ψ = α|01⟩ + β|10⟩ (map z ↦ cz, period m
needs |c| = 1, i.e. a unitarily twisted Heisenberg ferromagnet, which has no blockade limit and no residue labels).
So every parent with residue labels breaks parity, the order-r term F changes particle number by one, and mutual
fermionic statistics between the legs cannot be attached by a local (Jordan–Wigner) transformation. Local on-site phases
only produce gauge factors on the effective hop.

**Status of the requirements for this class.** (1) protected growing degeneracy: yes, residues, one exact tuning
q = q_m per m; (2) exchange at the hop order: yes, via the second leg; new requirement (2′) **miscibility**: the
label-diagonal energetics must not favour like labels. It fails here, structurally, because the FF parent kernel is
label-ferromagnetic. (3) locking was not reached.

## 2. Temperley–Lieb rank-one points: exponential quantum degeneracy, but a fixed, frozen alphabet

For e = |ψ⟩⟨ψ| with ψ = Σ_a |aa⟩ (O(4), the d=4 pair-flip class) or the Sp(4) singlet, e² = 4e and
H₀ = Σ e_i has an open-chain kernel of dimension 15, 56, 209, 780, 2911 for L = 2…6 [numerical, `tl_point.py`],
the Chebyshev sequence a_L = 4a_{L−1} − a_{L−2} with growth (2+√3)^L. That is larger than any classical d=2 face
(φ^L). The Sp(4) point is θ = 5π/4 on the Sp(4) circle of [tci_target_d4](../../tci_target_d4/README.md), next to the
region where c_half read 1.5 to 5.8 at L ≤ 12, which that study attributed to Dicke-type states.

[proved, standard] For ψ = Σ|aa⟩ every bond in span{1, e} preserves the irreducible word (cancel adjacent equal
letters), because e only rewrites aa as Σ_b bb. So the Krylov labels are words over a **fixed** four-letter alphabet
with no repeated neighbours (at most 3 choices per letter), in conserved order: the U = ∞ structure again, with the
alphabet not growing. Exchange needs a TL-breaking perturbation, and then the labels are single letters of a d ≤ 4
label chain. This point supplies exponential degeneracy, not a growing protected alphabet. The adversary's N2/N3 note
on the pair-flip class (composite labels protected by fragmentation, order conserved) is consistent with this. I did
not compute the first-order effective dynamics on the kernel.

## 3. Bottom line

* No d=4 family with growing c was found in this workstream.
* The ladder geometry does solve requirement 2 for residue labels [proved, 1b]. That exposes a further requirement,
  **miscibility (2′)**: like labels must not be energetically preferred. Labels inherited from frustration-free
  rank-one parents fail it, because the parent kernel is label-ferromagnetic [numerical 1c, heuristic reason]. Parity
  forbids the fermionic fix [proved].
* A positive construction would need a degenerate starting point whose kernel already contains **mixed** label words
  at zero energy, for example a parent with one residue per particle type, and a second leg for passing. At fixed d
  the number of types is bounded (≤ 3 at d=4), so the growth has to come from elsewhere.
* Route back to qubits: the ladder is exactly two qubit chains coupled by a rung (σ⁺σ⁻ + h.c. and nn). A qubit chain
  with range 3 and period 2 would emulate it. A single qubit leg cannot pass labels: that is the frozen-order
  obstruction of the earlier qubit studies.

## Files

`ladder_eff.py` (leading ladder model), `scan_content.py`, `scan_lam.py`, `scan_W.py`, `scan_ferm.py` (sector scans),
`micro_check.py`, `micro_check2.py` + `micro_check2_L8.txt` (literal-bond checks), `tl_point.py` (TL kernels).
Run from this folder with `OMP_NUM_THREADS=1 python3 scan_content.py 1 32 4 3` etc.
