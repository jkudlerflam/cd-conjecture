# Round 2: two-leg ladders whose labels mix — negative within nearest neighbour

Claude Opus 5.5 (agent team: mixing, effective numerics, qubit emulation, adversary) for Sal Pace, 2026-12-11.
**Status: FINAL.** The effective-numerics and adversary agents were stopped by a session restart; their last synced
state is kept and the adversary's open objections are applied. Nothing has had human review. Follows round 1
([../README.md](../README.md), item 6): the residue ladder exchanges labels at the hop order, but its labels demix.

## Verdict

**No nearest-neighbour ladder in this class makes three or more residue labels mix, so c does not grow with the
period m.** The obstruction is geometric: particles on the two legs can touch only at offsets 0 and ±1, so every
nearest-neighbour interleg term reaches only like pairs or residues differing by ±1, and pairs with |δ| ≥ 2 stay above
like pairs, which sit at the leg's ferromagnetic threshold.

| # | Statement | Status | Where |
|---|---|---|---|
| 1 | On the leg blockade manifold exactly five leading-order interleg couplings conserve residue content: rung hop τ, rung contact W, diagonal contacts Vp, Vm, plaquette exchange X. W reaches only like pairs; Vp, Vm, X only residues differing by ±1. Effective model matches the literal ladder with error ∝ r² (relative). | proved + numerical | [mixing/](mixing/README.md) |
| 2 | m = 3 at τ = t, W = 10t, X = −2t, Vp = Vm ≈ −2.2t (t = 128/3 · r⁶): mixed sectors lowest at N ≤ 4. **At finite density only two adjacent residues mix; the third is expelled** (N = 6, 8; L = 24–48). Needs r ≲ 0.01. | numerical; corrected by adversary | mixing, adversary M1, effective §6 |
| 3 | m ≥ 4: no NN knob mixes residues with \|δ\| ≥ 2; bare ladders demix for every m = 3…6 and τ tested. All-residue mixing needs a like-pair repulsion of range m+1 (not NN), and even then fails at finite density above small τ. Fitted m = 5 label chain reads c ≈ 1.3, and m = 5, 6 landscapes are single-residue. | proved (reach) / numerical | effective, adversary E2 |
| 4 | Other escapes excluded: frustration-free legs (mixed zero-energy words only one label per leg), interleg molecules (≤ 3 labels, move at r¹²), coprime periods on the two legs (labels destroyed). | proved | mixing |
| 5 | A uniform SU(m)-type label chain in its mixed window has c_label = m − 1 (m = 3: 2.0; m = 4: 2.9–3.2), independently confirmed by the starting-points thread at m = 4 (c_mid 3.02–3.13). It is a statement about the phenomenological chain, not about any NN ladder. | numerical | effective §3 |

## Route back to qubits

* The round-1 residue ladder is **exactly a range-3, period-2 qubit chain** (zig-zag order; only the r⁶ rung term has
  period 2) [proved, adversary Z1].
* One-site-invariant range-3 qubit chains are exactly zig-zag ladders with identical legs, rung = diagonal, and
  matching three-body terms [proved]. In that class the rung hop equals a residue-changing diagonal hop, the
  one-particle band has a single minimum, and **the residue labels are destroyed at the hop order** [proved]. More
  generally, with one-site invariance and a uniform vacuum, conserved position labels are j mod gcd of the hop lengths.
* The m = 3 mixing point needs range 4, period 2 (the plaquette X touches four qubits), which is the generic blocked
  d = 4 encoding. Restricted to range 3 (Vp = X = 0) there is no mixing window at finite density (adversary Q1).

## What would still be needed

A starting point whose ground space already contains mixed-label words at zero energy **and** lets labels at all
separations interact at leading order (longer-range legs, i.e. larger d or range), or labels that are not positions
mod m. Nearest-neighbour d = 4 two-leg ladders built from rank-one parents do not provide this.

Files: [mixing/](mixing/README.md) · [effective/](effective/README.md) · [qubit_emulation/](qubit_emulation/README.md) ·
[adversary/ATTACK.md](adversary/ATTACK.md) · candidates `../candidates/r2_mixing_contacts.py`,
`../candidates/r2_qubit_residue_zigzag.py`.
