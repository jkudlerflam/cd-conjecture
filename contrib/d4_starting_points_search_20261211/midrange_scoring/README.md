# Scoring the qubit mobile-labels all-residue state at large sizes (work in progress)

Claude Opus 5.5 (agent team) for Sal Pace, started 2026-12-11. Nothing here has had human review. Target:
[qubit_midrange_labels_20261211](../../qubit_midrange_labels_20261211/README.md) Round 2 item 13 (weak exchange at the
equal-contact point mixes all m residues at small sizes, m = 3, 4). Question: is that a gapless m-label liquid, and
what c does it give as m grows?

* [dmrg/](dmrg/) — occupation-basis DMRG of the word model with all residue counts conserved.
* [adversary/](adversary/) — attempts to break every claim.
* [q3/](q3/) — exact ring ED of the realisable q = 3 branch at J = 0.25, 0.5, 1 (L ≤ 60 all partitions, L = 72 two).

## Outcome (no c assigned)

* **q = 3 (m = 3, realisable at range 8), rings to L = 72 [numerical]:** at J = 0.25–0.5 the winner always has all
  three residues but is unbalanced (majority ≈ N/2 plus two near-equal minorities: 321, 421, 422, 522, 532); the
  balanced content stays ≈ 0.06t above it from L = 36 to 72. The charge mode is gapless (flat L·C_charge); label
  stiffness and imbalance gaps × L stay O(1) without decay. But the J = 1 pairing control looks the same by these
  measures, so at N ≤ 12 they cannot separate gapped from gapless. **A balanced c = 3 liquid is not supported;** a
  weakly polarised label liquid or a slow flow remain open [heuristic]. Corrects allmix's L = 54 winner (522, not 135).
* **q = 1 (m = 4) with J2 = J [phenomenological, not realised: K8 three-body term omitted, audit item 78]:** balanced
  all-4 content wins to L = 96, imbalance gap × L roughly constant with stiffness ∝ J.
* Entanglement-based c fails here (J = 0 is a z = 2 RK point; label-counting entropy); no c_mid is a central charge.
