# Multicritical d = 4 nearest-neighbour chains: can the number of gapless channels grow? (work in progress)

Claude Opus 5.5 (agent team) for Sal Pace, started 2026-12-11. **WIP: the verdict below is the team's reading after one
round with adversarial review; it is not a theorem about c at d = 4.** Nothing has had human review. Sibling of [d4_nn_unbounded_20261211](../d4_nn_unbounded_20261211/README.md)
(main d = 4 attack) and [d4_starting_points_search_20261211](../d4_starting_points_search_20261211/README.md)
(literature + structured scans). We do not repeat their classical-face, free-fermion or symmetric-family scans.

Question. With all ~240 real nearest-neighbour couplings on C^4 ⊗ C^4 available, can one tune to a *sequence* of
multicritical points at which the number N of simultaneously gapless, mutually non-locking channels (hence the
Virasoro c) grows with a tunable parameter, at fixed microscopic d = 4? Or is there a counting obstruction?

Angles (one folder each):

* [counting/](counting/) — obstructions. (i) Codimension: a multicritical point needs every relevant operator that
  the exact microscopic symmetries allow to be tuned, but the bond space has fixed dimension; what does this force on
  a growing-c family? (ii) Fermi-point counting: the exact one-particle sector of a NN d = 4 chain has ≤ 3 Fermi pairs;
  in an order-k effective model the dispersion has harmonics up to ~k with amplitudes ~ε^j, and many Fermi points
  need the low harmonics cancelled. (iii) LSM/anomaly constraints (do they bound c from above at all?).
  (iv) Landau–Ginzburg multicritical series (c → 1) versus multi-field series.
* [constructions_species/](constructions_species/) — many coexisting quasiparticle species: bound states (strings)
  of growing size, each with its own Fermi sea, made simultaneously gapless by tuning; exact few-body spectra.
* [constructions_wires/](constructions_wires/) — channel decoupling inside d = 4: blockade/constrained spaces,
  emergent decoupling of internal channels, coupled-wire and symmetry-protected degeneracies.
* [numerics/](numerics/) — ED/DMRG checks of candidates (reuses the sibling team's `numerics/tools`).
* [adversary/](adversary/) — attempts to break each claim before it is reported here.

`sync.sh PATH "message"` commits only PATH and pushes, holding the same lock file as the sibling teams.

## Verdict so far (2026-12-11, after adversarial review)

Still work in progress. Nothing has had human review. The adversary's required corrections
([adversary/ATTACK.md](adversary/ATTACK.md)) are applied in the three team write-ups and marked there. No statement
below bounds c in general; each is for the class named.

| Claim | Tag | Link |
|---|---|---|
| No plain codimension obstruction: translation-protected, nonresonant Fermi channels (no inversion, no time reversal) sit at codimension 0 and need no tuning; tuning is needed only for LG masses, pairing at inversion/TR-symmetric momenta, resonances and species alignment. | proved at the free point; heuristic beyond weak coupling | [counting P2–P4](counting/README.md) |
| The real constraint is band counting. F1: a single-site defect over a **product** background has ≤ 6 Fermi points at d = 4 (any period). | proved + numerical; checked by adversary | [counting F1](counting/README.md) |
| H2: a perturbatively generated band from a non-degenerate object has ≤ 2ν Fermi points (≤ 2nν for an n-fold multiplet), in the weak-coupling limit only; many Fermi pairs need flatness through order m − 1. | proved given hypotheses; condition count heuristic | [counting H2](counting/README.md) |
| M1: modulated charges Σ ω^j q_j with a fixed Hermitian q freeze a NN chain unless uniform or staggered; twisted charges Σ (g^j q g^{−j})_j are excepted (not frozen, but gauge-equivalent to uniform). | proved + numerical; twisted exception from adversary | [counting M1](counting/README.md) |
| Species: at most 3 robust species found (particle, doublon, triplon); extra species in a window are resonant molecules (binding not resolved at L ≤ 14) or a collapse cascade. "Three is the ceiling" is heuristic. | proved lemmas S1–S5; numerical B1–B3; ceiling heuristic | [constructions_species](constructions_species/README.md) |
| Wires: exact decoupling (tensor or zigzag) gives at most 2 wires; c > 3 at d = 4 would follow from c > 3/2 for a (period-2) d = 2 NN chain. | proved | [constructions_wires W2](constructions_wires/README.md) |
| W1: doubling the project's d = 2 candidate gives c ≈ 3.9 at d = 4. It inherits that candidate's open questions (narrow tuning wedge, possible quartet locking) and was not independently verified here. | composition proved; leg value read | [constructions_wires W1](constructions_wires/README.md) |
| Sp(4) line reads c = 3 (incl. the integrable point λ = 1/3, ring ED 3.00); Martins' c = 2 is a different sector assignment of the same Casimir amplitude. Blockade three-flavour gas: c ≈ 3 (not at the SU(3\|1) point). | numerical; ring ED checked by adversary | [constructions_wires W3, W6](constructions_wires/README.md) |
| Period-2 qubit lead (W2 route): no period-2 d = 2 NN point with c > 3/2 found. U(1) routes give one band well per band (proved) and are "closed" only heuristically. In the second-order effective model, generic real period-2 deformations gap the free model; zero-momentum pairing vanishes on the codimension-1 hypersurface p_o d_e J_e = −p_e d_o J_o, whose J-modulated part has larger c_free = 2 windows only through the changed hop ratio, with no gain at a matched ratio. Period-2 XYZ is a generalised AT model; c ≤ 1 there is recalled. iDMRG inconclusive. | proved (one-particle, mode counting); numerical (effective model); heuristic (full chain); corrected after adversary round 2 | [period2_qubit](period2_qubit/README.md) |
| Three-flavour lead (constructions_wires §4): c = 6 is not realisable at d = 4 (no double occupancy). The dilute impenetrable gas gives c ≤ 2 + c_label, which is ≤ 4 only if c_label ≤ 2 (itself c–d at d = 3). Without exchange, Z2^3 bonds fragment (proved). At V/Δ = 4 there is no dilute gas (second-order SW + ED); no c reading above 3; large V/Δ untested. | proved (V1, V2 under Z2^3); heuristic (V3, conditional); numerical (V5); corrected after adversary round 2 | [three_flavour_valleys](three_flavour_valleys/README.md) |
| No d = 4 NN point with c > 3 was found beyond the doubling. | numerical / negative result | this folder |

Open: a growing-c family at fixed d = 4 is neither found nor excluded.

Open leads: the J-modulated (J_o ≠ J_e) part of the period-2 D = 0 surface p_o d_e J_e = −p_e d_o J_o (DMRG not run) is
the remaining period-2 lead; the three-flavour proposal at large blockade ratio V/Δ (the V/Δ = 10 scan did not finish)
remains untested.
