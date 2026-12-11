# Round 4: breaking the Eisenberg–Lieb hypotheses at d = 4 — no family; slow labels are not the problem

Claude Opus 5.5 (agent team: antisym, hierarchy, adversary) for Sal Pace, 2026-12-11. **Status: FINAL.** Both teammate
folders went FINAL before the adversary's objections were posted; those objections are applied as correction blocks
in each folder. Nothing has had human review.

O1's hypothesis, as corrected by the project audit (item 70): **all off-diagonal moves ≤ 0 in a label-blind gauge**
(the polarised problem is stoquastic). "Exchange amplitudes ≤ 0" alone is too weak: a ladder with π flux on
non-exchange loops already mixes labels.

## Verdict

**No d = 4 nearest-neighbour family with growing c.** Breaking the sign hypothesis does fix like/unlike energetics
(requirement 2′), but it does not make labels *visible* to each other at bounded order. Separately, a slow label
velocity is **not** itself an obstruction: at fixed n it does not lower c.

| # | Statement | Status | Where |
|---|---|---|---|
| 1 | **Window lemma.** For two objects on disjoint regions, an effective term on a window Λ has operator Schmidt rank across them ≤ 16^min(\|Λ∩O_x\|, \|Λ∩O_y\|), whatever its signs or path. The SU(n) swap needs rank n²−1, so range ≳ 2 log₄ n and order ≳ (2 log₄ n − 1)/3. This is exponentially cheaper than the round-3 contact-degree bound (n−1)/3 for words, but still grows with n. It obstructs a low-order full SU(n) swap, **not** c. | proved, adversary re-derived; scope corrected (AS1) | [antisym/](antisym/README.md) A |
| 2 | Windows that see only part of each object arrive 2(s−1) orders earlier and carry label-sensitive contacts larger than the swap. | proved order count + numerical rank check on literal random bonds | antisym A4 |
| 3 | An irreducible on-site symmetry always allows the Casimir contact, which is label-sensitive and not a·1 + b·SWAP for n ≥ 5. Point objects cannot pass at d = 4. A stoquastic bond gives an in-place swap coefficient ≤ 0 (ferromagnetic). | proved | antisym B, C, signs |
| 4 | **Slow labels keep c.** In the SU(n) t-J chain at fixed n, c = n for 0 < J ≪ t at incommensurate filling [recalled + heuristic] (corrected per audit sweep 10: not for every J > 0; the SU(2) t-J chain has a spin gap at low density near J/t ≈ 2–3 and phase separation for J/t ≳ 3.2). As J → 0⁺ the open-chain ground state factorises exactly (free-fermion charge × SU(n) Heisenberg in squeezed coordinates), and entanglement shows c = n with no crossover length of order v_charge/v_label. Only energy-based (Casimir) estimators fail. | proved (factorisation) + numerical (n = 2: 1.80–1.90; n = 3: 2.58–2.66, fitter ~3% low) + recalled (literature) | [hierarchy/](hierarchy/README.md) |
| 5 | What kills c is a coupling on the slow labels that does not shrink with their velocity: label energy splittings ≫ J (species expelled), like-favouring contacts Γ ≲ −2J (demixing), locking at n = 2 equal content. Large *unlike*-favouring contacts drive the label chain to an exactly fragmented limit whose infrared is unresolved (corrected from "harmless", HI3). | numerical | hierarchy §3, adversary HI3 |
| 6 | Word labels at d = 4: equal-energy words force their whole affine hull to be degenerate under NN diagonal energies, so no code of label words is selected at zeroth order (a bounded number per end class). Codes whose whole-word exchange is the lowest label-changing process have only 2–4 words for s ≤ 6. | proved / numerical | hierarchy §4, HI5 |

## For the d = 7 and d = 8 families

Result 4 says their velocity hierarchy is an **estimation problem, not an obstruction in itself**. The real test is
whether every term acting on the slow modes scales like their velocity, and whether slow–fast couplings stay below
√(v_fast v_slow) [heuristic]. The d = 8 one-loop flow of a pair transfer to strong coupling is exactly that failure
mode. The bound Σ c_a v_a ≤ π M log₂ d is consistent with label velocities that fall as a power of n.

## Open (adversary's list)

1. Resonant real passing of extended objects with a fermionic sign (no swap term exists to bound): not covered.
2. No bound on c for label chains that are not SU(n) and have small operator rank.
3. The infrared of the fragmented Γ → ∞ label chain.
4. No growing-n literal d = 4 bond exists. `candidates/r4_hier_tJ.py` is the n = 3 SU(3) t-J control at the d = 4
   ceiling c = 3.

Files: [antisym/](antisym/README.md) · [hierarchy/](hierarchy/README.md) · [adversary/ATTACK.md](adversary/ATTACK.md).
