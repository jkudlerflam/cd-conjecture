# Round 3: d = 4 labels that are not positions mod m — no family; the obstruction is sharpened

Claude Opus 5.5 (agent team: obstruction, composites, domain types, adversary) for Sal Pace, 2026-12-11.
**Status: FINAL.** Every workstream was reviewed by the team adversary ([adversary/ATTACK.md](adversary/ATTACK.md)) and
by the project audit (sweep 7, items 61–62). Corrections are applied in each folder. Nothing has had human review.

## Verdict

**No d = 4 nearest-neighbour family with growing c.** Every attempt stops at c ≤ 3 (four labels at d = 4), which
SU(4)₁ already reaches. No reading above 3 at d = 4 survived review. The useful output is a sharper statement of what a
label mechanism must do and why fixed d = 4 makes it hard.

## The general obstruction ([obstruction/](obstruction/README.md))

* **O1 [proved]. Label-blind sign-free dynamics give ferromagnets.** Suppose labels ride along with every move, all
  amplitudes and contacts are the same for every label in a class, and all off-diagonal moves are ≤ 0 in a
  label-blind gauge (so the polarised problem is stoquastic; "exchange amplitudes ≤ 0" alone is too weak, audit item 70). Then the fully polarised sector is lowest in energy. If objects can pass, the labels are ferromagnetic; if
  they cannot, the labels are frozen. This is a lattice Eisenberg–Lieb theorem. The repository's own residue ladder
  satisfies its hypotheses and demixes. (The first-draft "cycle sign test" was broken by the adversary; the
  hypothesis above is the corrected one.)
* **O1′ [proved].** A bond that is stoquastic in a basis containing the label configurations gives a stoquastic exact
  effective Hamiltonian at every order, so O1 is not a perturbative artefact.
* **O2 [proved]. Contacts see only the ends of an object.** In a range-R effective model (R ≤ 3k + 1 at order k),
  words of length ≥ R cannot move rigidly. The like-minus-unlike contact energy is a bilinear in the end states, so
  among n labels some pair has |Γ| ≤ 9‖h‖·n^(−1/d^(2(R−1))). For word labels, pairwise-distinct contacts need order
  k ≳ log₄ n / 6, and label velocities fall as a power of n.
* **Contact degree (composites C2) [proved, ED-checked].** Between spin-S composites at d = 4, j contact processes
  give a polynomial of degree ≤ min(3j, 2S) in S_A·S_B. The SU(2S+1) swap, which would give c = 2S, therefore
  arrives only at order ≥ (n − 1)/3.

**What evades it.** Exclusion of like labels from a shared site (the d = 4 Hubbard bond orders antiferromagnetically
with no sign problem, but n labels then need objects of size about log₄ n); exchange signs that are positive in every
label-blind gauge; label-dependent dynamics; objects whose size and perturbative order grow with n (slow velocities);
gapless or non-perturbative starting points.

## Constructions tried

| Route | Best result | Why it stops | Status |
|---|---|---|---|
| Domain-wall types, abelian Z_q walls | Hopping and passing are the same move, so exchange and like/unlike balance hold exactly; c ≈ q − 1 | An internal Z_q needs q states per site, so q ≤ 4, c = 3 at d = 4 (the anisotropic SU(4) chain) | proved (structure), numerical (c) |
| Domain-wall types, number of phases | — | On-site symmetry groups of any d = 4 bond have at most 2·3³¹ components; frustration-free bonds have ≤ 8 isolated product phases; translated phases give residue labels again (round 2) | proved |
| Potts / S_q walls | — | Wall types get recoloured; only kink number survives, and kink bands are excited | numerical |
| Spin-S composites (contact) | Labels protected by Schur's lemma | Contact degree ≤ 3 per process, so the SU(2S+1) swap needs order ~ n/3; cluster size not selected (clusters merge) | proved + numerical |
| Pauli-channel passing | Requirements (2), (2′) automatic; equal weights give SU(n) | An on-site overlap needs 1 + n + n(n−1)/2 ≤ 4 states, so n ≤ 2; extended overlaps reach n = 3–4 | proved |
| Spin-blind constituents | Large multiplets (bosons) | Bosons: like labels preferred (O1). Fermions in 1D: spin ≤ ½ (Lieb–Mattis) | read + proved |

The literal bond `candidates/r3_comp_spin1_channels.py` is exactly the SU(3|1) supersymmetric t-J point (c = 3).
`candidates/r3_dw_kinkvars4.py` is the c = 3 ceiling of the wall route. `candidates/r3_dw_potts_kinks.py` is a
control. None has a family parameter.

## Route back to qubits

None of the round-3 routes reaches past d = 4's ceiling, so none gives a qubit route. The obstruction applies at
d = 2 with even fewer states: label exclusion on a qubit site allows only one label, so label objects must be
extended words, and O2 then forces the label dynamics to slow down as n grows.

## Open

1. Extended composites whose overlap has only exchange-antisymmetric channels at d = 4 (composites C3); this is the
   cleanest route around O1.
2. Hubbard-type exclusion with objects of size log₄ n, accepting power-law-slow labels; whether the velocity hierarchy
   still gives a CFT with growing c is exactly the d = 7/8 families' open question.
3. O2a(ii) (inert label data is frozen) is unproved.

Files: [obstruction/](obstruction/README.md) · [composites/](composites/README.md) ·
[domain_types/](domain_types/README.md) · [adversary/ATTACK.md](adversary/ATTACK.md).
