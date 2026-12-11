Status: FINAL

# Qubit emulation of the two-leg ladders: period 2 is needed at range 3 (round 2)

Status: FINAL (2026-12-11). Claude Opus 5.5 for Sal Pace, 2026-12-11. Nothing here has had human review.

Tags: [proved] = argument given here; [numerical] = finite computation, script named; [heuristic] = not controlled.
Every site below is one physical qubit, with no markers or vacancies. Range = number of consecutive qubits a term touches.

**Zig-zag order.** Qubit j, with A_x = 2x and B_x = 2x+1. Leg bonds A_x–A_{x+1} and B_x–B_{x+1} are (j, j+2) bonds
(range 3). Rungs A_x–B_x = (2x, 2x+1) and diagonals B_x–A_{x+1} = (2x+1, 2x+2) are nearest neighbour. The other
plaquette diagonal A_x–B_{x+1} = (2x, 2x+3) has range 4.

## Summary

| Ladder ingredient | qubit range | one-site invariant? |
|---|---|---|
| Leg parents P(A_x,A_{x+1}), P(B_x,B_{x+1}), same P on both legs | 3 | yes: Σ_j P(j, j+2) |
| Chemical potential −μ(n_A + n_B) | 1 | yes |
| Rung hop τ, rung contact W | 2 | only together with an equal diagonal hop and contact (B_x–A_{x+1}) |
| Mixing team's Vm n_B(x) n_A(x+1) | 2 | only if Vm = W (and τ_diag = τ) |
| Mixing team's Vp n_A(x) n_B(x+1) | 4 | no |
| Mixing team's plaquette pair exchange X | 4 (four distinct qubits, any order) | no |

* **The round-1 residue ladder is exactly a range-3, period-2 qubit chain** [proved, identity of operators]:
  H = Σ_j P(j, j+2) + r⁶ Σ_j (−μ n_j) + r⁶ Σ_x [τ (σ⁺_{2x}σ⁻_{2x+1} + h.c.) + W n_{2x} n_{2x+1}].
  The only period-2 piece is the order-r⁶ rung term. Everything else is one-site invariant.
* **The one-site-invariant version (rung = diagonal) loses the residue labels at the hop order** [proved at the
  level of the leading model; leading model checked against the literal qubit chain, numerical]. So label exchange
  and demixing are moot there: there are no labels.
* **No one-site-invariant chain with a translation-invariant vacuum can carry the ladder's residue labels, at any
  range** [proved for one-body labels; many-body consequence heuristic]. A period-2 vacuum would be needed. The
  natural range-3 attempt (each leg chooses its parent from the middle qubit, Néel background) fails at order r⁴
  [numerical].
* **Mixing mechanisms.** The m = 3 mixing point of [../mixing/](../mixing/README.md) needs Vp and X, hence range 4
  and period 2 (the generic blocked d = 4 encoding; the zig-zag gives nothing shorter). Restricted to range 3
  period 2 (Vp = X = 0) the leading model shows at best two-residue mixtures and never the three-residue sector
  lowest [numerical, few-body].
* The range-3 commutant obstructions of [qubit_range3_20261210](../../../qubit_range3_20261210/constructions/README.md)
  do not forbid any of this: they concern exactly conserved charges, and here residue content is conserved only by
  the leading model [proved, by inspection]. The period-2 ladder is a counterexample, at period 2, to that study's
  heuristic that a range-3 qubit chain has "no spare level" for a label to pass.

## 1. Which blocked d = 4 bonds are range-3 qubit chains [proved]

Blocking qubits (2x, 2x+1) into a d = 4 site x, a blocked NN bond acts on (A_x, B_x, A_{x+1}, B_{x+1}).

* **Range 3, period 2** ⇔ the bond has no term that touches both A_x and B_{x+1} (the qubits at chain distance 3).
  Allowed: any on-site (rung) term, any term on (A_x, B_x, A_{x+1}) and on (B_x, A_{x+1}, B_{x+1}). This includes
  both leg bonds, rungs, the diagonal B_x–A_{x+1}, and three-body terms.
* **Range 3, one-site invariant** ⇔ in addition the two three-qubit windows carry the same operator in chain order:
  h3(A_x, B_x, A_{x+1}) = h3(B_x, A_{x+1}, B_{x+1}), and likewise h2(rung) = h2(diagonal) and h1(A) = h1(B). In
  ladder language: identical legs, rung term = diagonal term, and the three-body terms on the two triangles of each
  plaquette related by the one-qubit shift. (The chain reflection j → −j also exchanges rungs and diagonals.)
* No ordering of the ladder's qubits puts all four qubits of a plaquette within three consecutive sites, so X (a
  four-qubit operator) needs range ≥ 4 in any qubit encoding. With legs at range ≤ 3, the uniform zig-zag is the only
  ordering (alternating the rung orientation puts one leg at distance 3), so Vp is range 4 as well.

`candidates/r2_qubit_residue_zigzag.py` has `qubit_terms()` (literal ring terms) and `bond()` (16×16 blocked bond),
variants `period2` and `onesite`. `period2` equals `candidates/quantum_residue_ladder.bond` to 0.0 at two parameter
sets. The adversary rebuilt the qubit ring independently and confirmed both variants to 6e-14 (ladders_r2/adversary,
Z1).

## 2. The one-site-invariant zig-zag chain

H = Σ_j [ P(j, j+2) + r⁶ ( τ(σ⁺_jσ⁻_{j+1} + h.c.) − μ n_j + W n_j n_{j+1} ) ],  P = |ψ⟩⟨ψ|,
ψ = q r²|00⟩ − r|01⟩ + r|10⟩ + |11⟩, q = tan²(π/m).

**2a. Leading model** [proved by the round-1 argument]. At r⁶ = 0 the two sublattices are two decoupled copies of the
period-m leg parent. All r⁶ terms are first order on the product of the leg low spaces, and the q = 1 leg dynamics is
itself at order r⁶. So the leading model is H_A + H_B + τ(R + D) − μN + W(contacts), with R the rung hop
A_x ↔ B_x and D the diagonal hop B_x ↔ A_{x+1} (`zz.eff_zigzag`). Particle number is conserved; residue content is not.

**2b. Check against the literal chain** (`check_zigzag.py`, m = 4, τ = 1.3, μ = 0.5) [numerical]:

| check | r = 0.12 | 0.06 | 0.03 |
|---|---|---|---|
| L = 8 rungs, legs exact, all 169 levels: max \|E/r⁶ − E_eff\|, W = 0 | 0.460 | 0.165 | 0.055 |
| same, W = 0.7 | 0.504 | 0.224 | 0.101 |
| same, μ = −0.4 | 0.572 | 0.199 | 0.068 |
| period-2 control (τ_D = 0), W = 0 | 0.257 | 0.074 | 0.019 |
| L = 6 rungs: full 12-qubit ED vs leg-product, 8 lowest levels, max diff | 0.014 | 0.003 | 0.0007 |

The leading-model bandwidth is about 25. Both steps converge: leg-product → leading model at O(r)–O(r²) relative,
literal → leg-product at O(r²). (L = 6 is not a multiple of m, so only the literal-vs-leg-product column is
meaningful there; the leg leading model assumes m | L.) A full 16-qubit literal ED at L = 8 was too slow for the
budget with these hierarchies.

**2c. Labels are destroyed** [proved]. One particle: the leg hop is by m leg sites = 2m chain sites, the NN hop by one
chain site, so the one-particle band is

  e(k) = 2 − 2 cos(2m k) + 2τ cos k − μ   (chain momentum k; m = 4, `onebody.py` agrees to 1e-14).

The 2m-fold valley set of the first term (residue labels, by the valley/residue duality of
[qubit_mobile_labels](../../../qubit_mobile_labels_20261210/README.md)) is split at the hop order; the minimum is
unique (k = π for τ > 0). The period-2 control has the residue-degenerate bands 2 − 2cos(4p) ± τ − μ (4 degenerate
minima). In the many-body leading model the content-changing matrix elements equal τ, the N = 2 and N = 3 ground
states are non-degenerate (period-2: 4-fold, one per residue) and only 0.68 / 0.50 of their weight is on
single-residue configurations (L = 16, `onebody.py`). **Exchange at the hop order is therefore not a question here:
the labels themselves do not survive.** What remains is a single-species constrained gas; its c was not computed
[heuristic: expected ≤ 1].

## 3. Why one-site invariance cannot host the residue ladder

**Lemma [proved].** Let H be invariant under the one-qubit translation T and have a T-invariant vacuum with a
one-particle band. The one-particle effective Hamiltonian commutes with T, so it is a hopping with amplitudes t(s)
depending only on the displacement s. A position label f(j) is conserved by all moves iff f(j + s) = f(j) for every s
with t(s) ≠ 0, i.e. f depends only on j mod g, g = gcd{s : t(s) ≠ 0}. In the ladder, the passing move is a rung hop
(s = +1 from an even site); T-invariance forces the same amplitude at s = +1 from odd sites (the diagonal), so
g = 1. To keep residue labels mod M one needs t(s) = 0 for all s ≢ 0 mod M, and then there is no short label-preserving
move into a second channel: the particle can only hop by multiples of M, as on a single leg.

**Consequences [heuristic].** Passing must then come from a hop by ≥ 2M over a particle, or from a virtual excursion
through the other sublattice, which costs an energy denominator and arrives at higher order than the hop (the
"two orders late" exchange of qubit_mobile_labels). Escapes: a vacuum that breaks T (period 2), or a T-invariant
H whose relevant one-body sector is not T-invariant.

**The Néel attempt fails** (`neel.py`) [numerical]. Conjugating the ladder by X on the B qubits gives legs P on A
(particles 1 on background 0) and P̃ = (X⊗X)P(X⊗X) on B (particles 0 on background 1). A range-3 one-site-invariant
H'' = Σ_j [n_{j+1} P(j,j+2) + (1 − n_{j+1}) P̃(j,j+2)] lets each leg pick its parent from the middle qubit. But a B
particle (middle qubit 0) switches the A-pair term to P̃, which costs 1 on the A background and creates an A particle
next to it with amplitude r (⟨001|h|000⟩ = r, exact). On rings of 12 qubits the period-2 twisted ladder H' has
≥ 4 exact zero modes and 100 levels below r², while H'' has no zero mode, 52 levels below r², and its lowest levels
spread at 1.6e-4 (r = 0.1) and 1.0e-5 (r = 0.05), i.e. scale r⁴ ≫ r⁶. The defects become bound A–B composites (Néel
phase slips), not leg particles. Any one-site-invariant range-3 term sees the window 000 both as "A background, B
particle, A background" (must be free) and as part of two adjacent B particles (must be blockaded), so the
distinction must come from longer windows [heuristic].

## 4. The mixing team's mechanisms

[../mixing/README.md](../mixing/README.md) (FINAL) finds a few-body mixing window at m = 3: τ = t, W = 10t,
Vp = Vm ≈ −2.2t, X = −2t (couplings × r⁶).

* **Zig-zag one-site-invariant: no** [proved]: τ ≠ 0 drags in an equal diagonal hop (§2c, §3), and W ≠ Vm.
* **Smallest range: 4, period 2** [proved]: X acts on four distinct qubits; Vp couples A_x with B_{x+1} at distance 3.
  Range 4 period 2 is exactly the generic blocked d = 4 chain (qubits A_x, B_x per site), so emulation gives nothing
  beyond the d = 4 statement.
* **Range-3, period-2 restriction (Vp = X = 0, keep τ, W, Vm)** (`range3_mixing_scan.py`, the mixing team's leading
  model, units of t, energies relative to threshold as in their `sectors.py`) [numerical, few-body]:
  - coarse grid τ ∈ {0.3, 1, 3}, W ∈ {0, 10}, Vm ∈ [0, −12] at (L, N) = (36, 4) and (48, 3);
  - fine grid τ ∈ {0.1, 0.3, 0.6, 1}, W = 10, Vm ∈ [−1, −4] step 0.25 at (36, 4), (48, 4), (72, 3).
  A mixed sector is lowest and unbound only in narrow strips: N = 4 at τ = 0.3, Vm ∈ {−1.25, −1.5} and τ = 0.6,
  Vm ∈ {−2.25, −2.5} (L = 36), shrinking to Vm = −1.5 alone at L = 48 (τ = 0.3), always the two-residue 022;
  N = 3 at τ = 0.1, Vm = −1 and τ = 0.3, Vm = −2 (L = 72), always 012. The strips at N = 3 and N = 4 do not
  coincide: at the N = 4 points (τ, Vm) = (0.3, −1.5) and (0.6, −2.5) the like sector 003 is lowest at N = 3 for
  L = 36, 48 and 72. The three-residue sectors 111 / 112 are never lowest unbound. (The L = 48, N = 4 fine scan was
  stopped by its time limit after τ = 0.3, Vm = −2.) Without X, the unlike
  attraction binds (2,2) clusters first, as the mixing team found for X = 0.
  Data: `data/r3mix_*.txt`.

## 5. Range-3 commutant obstructions (qubit_range3_20261210/constructions)

* Route (a)3 "exact residue charges with m ≥ 3 force H diagonal" assumes one-site invariance and exact conservation of
  N_r mod m. Our models conserve residue content only in the leading model (P does not conserve particle number), and
  the working one is period 2. Not forbidden [proved, by inspection of hypotheses].
* Route (a)1 frozen buffers / (a)2 conserved markers: no exactly conserved markers here. Not applicable.
* Route (a)4 heuristic ("a channel's quantum number must pass through sites holding the other channels; one qubit per
  site has no spare level"): the period-2 range-3 residue ladder passes labels at the hop order through the other
  sublattice (round 1, item 1b, which carries over verbatim since the Hamiltonian is identical). So at period 2 this
  heuristic is false; at one-site invariance §3 gives the precise version of it for T-invariant vacua.

## Files

* `../../candidates/r2_qubit_residue_zigzag.py`: `bond()` and `qubit_terms()`, variants `period2`, `onesite`.
* `zz.py`: literal ring builder, zig-zag leading model with independent rung / diagonal couplings.
* `check_zigzag.py`: literal vs leading model (`python3 check_zigzag.py 8 1.3 1.3 0.5`; add `--full` with L ≤ 6).
* `onebody.py`: bands and residue content (`python3 onebody.py 16 1.0 2`).
* `neel.py`: Néel-background attempt (`python3 neel.py 12 0.1`).
* `range3_mixing_scan.py`, `data/`: mixing restricted to range 3 (`python3 range3_mixing_scan.py 36 4 fine`).
