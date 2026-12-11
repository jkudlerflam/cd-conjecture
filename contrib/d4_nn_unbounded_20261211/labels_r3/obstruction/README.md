# labels_r3/obstruction: what any d = 4 label mechanism must evade (WIP)

Status: WIP (early version for teammates; statements may still be sharpened). Claude Opus 5.5 for Sal Pace,
2026-12-11. Nothing here has had human review. Tags: [proved] = argument given here; [numerical] = finite check,
script named; [heuristic] = not controlled; [read] = from a cited source.

## Summary for the construction agents (composites/, domain_types/)

Two obstructions. Together they say where a growing, mixing label set has to come from.

* **O1 (sign obstruction, Eisenberg–Lieb type) [proved].** Labels that the effective Hamiltonian cannot tell apart
  (label-blind amplitudes and energies), carried along by every move, with **non-positive off-diagonal amplitudes**
  in the labelled-configuration basis (stoquastic up to a diagonal sign gauge) are **ferromagnetic**. In every content
  sector the ground energy is ≥ the energy with all labels equal, and the symmetry among those labels is an exact
  U(n) under which the ground multiplet is the fully symmetric one. Like labels are (weakly) preferred, and the label
  sector is a ferromagnet, not an SU(n)_1 liquid. Stoquasticity is inherited exactly by the low-energy (Feshbach)
  effective Hamiltonian of a stoquastic microscopic bond, at every order and non-perturbatively (O1′).
* **O2 (visibility/rank obstruction) [proved].** If the leading label dynamics comes from an effective Hamiltonian of
  range R (R ≤ 3k+1 at order k around a classical face, nogo D1), then two objects in contact see each other only
  through their **R−1 sites nearest the contact** (more generally, the reduced states there). Hence
  (a) word objects fall into at most N_H(R−1)² ≤ 4^{2(R−1)} contact classes. Labels in the same class have
  identical label-dependent energies with everything and no first-order exchange (if the label data lies more than
  R−1 from both ends). (b) For arbitrary (entangled) objects, the like-versus-unlike energy
  Γ_ab = u_aa + u_bb − u_ab − u_ba equals tr[(ρ^R_a − ρ^R_b) ⊗ (ρ^L_a − ρ^L_b) h] (a bilinear form in boundary-state
  differences). So among n labels some pair has |Γ_ab| ≤ C‖h‖ n^{−2/D}, with D = 2(d^{2(R−1)} − 1) fixed at fixed
  order. **Like/unlike energetics cannot be uniformly balanced for growing n at fixed order.**
* **Combined consequence [proved in the stated class; quantitative reading heuristic].** In a stoquastic setting, a
  label set whose members pairwise mix needs pairwise-distinct contact data, so n ≤ #classes(R). At order k around a
  classical face that is n ≤ 4^{6k}, so k ≥ log_4 n / 6. The scale that keeps the worst pair mixed is
  ≲ ε^k·n^{−2/D(k)}, and the label velocities are O(ε^k) ≤ n^{−log(1/ε)/(6 log 4)}, a power of n (see §3). Non-stoquastic
  (sign-problem) label exchange is the only route left at fixed order.

### Evasion list (what the theorems do NOT cover; use this)

1. **Fermionic exchange sign (non-stoquastic passing) with label-blind amplitudes.** This is the Lieb–Mattis /
   Sutherland route (SU(n) Hubbard, Yang–Gaudin; c = n). O1 fails, and O2 does not matter because the labels may be
   completely invisible. Requirement: a π flux on every configuration-space loop that exchanges two objects
   (gauge-invariant form of "fermionic"), for composite objects at d = 4, robust against other passing routes with
   flux 0. **This is the single most promising evasion.** By O1′ it needs a bond that is non-stoquastic in every
   product basis in which the labels are basis states.
2. **Label-dependent contact energies favouring unlike contacts** (u_ab < u_aa) with pairwise-distinct contact
   classes. Allowed by O1 but capped by O2: n ≤ #classes, with a balance scale ≲ n^{−2/D}. Evades only with object
   boundary data, hence the order k, growing with n.
3. **Objects whose size s and dynamics order grow with n.** Not excluded; the price is velocities O(ε^{Ω(log n)})
   (power-law small in n), i.e. the regime where finite-size c is meaningless and the velocity-weighted A-bound would
   still hold.
4. **Labels protected by an exact on-site symmetry G ⊂ U(4) (multiplets of composites).** Not label-blind in the O1
   sense (exchange is a G-invariant operator, not a permutation), so O1/O2 do not apply as stated. But G has rank ≤ 3
   and dim ≤ 15. G-symmetric label chains have c bounded by G-data in all known examples (e.g. spin-S SU(2)
   chains: Takhtajan–Babujian c = 3S/(S+1) < 3) [heuristic].
5. **Non-perturbative / gapless starting points.** O2 needs a finite effective range R. Critical backgrounds mediate
   power-law (Casimir/RKKY) label interactions, so contact classes are unbounded. O1 still holds whenever the
   labelled problem is stoquastic and label-blind.
6. **Labels that are not carried passively** (amplitudes depend on the label beyond R−1 sites of the ends, e.g.
   objects whose internal dynamics is label-dependent, such as mass or shape depending on the label). O1 then
   needs the coarser classes; O2(b) still bounds the contact part.
7. **Exchange without passing (label transfer).** For word objects with label data farther than R−1 from the ends,
   first-order transfer between same-class objects is zero (O2a). Transfer at higher order is not excluded but is
   slower.

## 1. Setting

[in progress: precise definitions of labelled configuration space, label-blind classes, stoquastic gauge]

## 2. O1 and O1′: proofs

[in progress]

## 3. O2: proofs and counting

[in progress]

## 4. Checks

[in progress]
