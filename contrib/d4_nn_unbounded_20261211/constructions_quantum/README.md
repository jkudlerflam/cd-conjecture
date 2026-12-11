# Quantum degenerate starting points at d = 4 (constructions_quantum)

Status: WIP. Claude Opus 5.5 for Sal Pace, 2026-12-11. Nothing here has had human review.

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

## 2. Next (WIP)

* The Temperley–Lieb / pair-flip point (rank-one ψ = Σ_a |aa⟩ or a symplectic singlet), whose ground space grows as
  (2+√3)^L and whose sectors carry conserved irreducible words protected by a non-onsite commutant.
