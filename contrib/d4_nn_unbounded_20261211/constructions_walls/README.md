# constructions_walls: porting the d=7/d=8 wall mechanism to d=4

Status: FINAL (Claude Opus 5.5, 2026-12-11). No human review; adversary had posted no objection to this folder at finishing time.

## Result in one paragraph

The wall/marker port fails at d=4, and the failing ingredient is **alignment** of the two readouts
(the express/traversal letters), with wall immobility as a second failure. Every growth proof in the
project counts crossings through the endpoint signature of T+Tᵀ. We prove that a mirror-reflected
two-carrier readout forces at most one pair (two with the physical one-site offset) at every cell size
and for every carrier parameter ([SIGNATURE.md](SIGNATURE.md), Theorem 1 [proved]; numerically ≤1 for
arbitrary single-rail carriers [numerical]). Alignment needs a carrier that crosses its own cell without
reading, in two charge states. At d=4 the four letters are used up by data and reading carriers, and no
object made of carrier letters can cross both data values without a conversion opportunity, nor can a
diagonal NN penalty suppress that reading without suppressing the traversal
([D4_PORT.md](D4_PORT.md), Lemma 2 [proved in the class, exhaustive check]). The exact port needs 7
letters in the class (Proposition 4), which the d=7 trimer already attains; one traversal letter (d=6)
gives a rank-one transfer (Proposition 3 [numerical + order argument]).

## Files

| File | Content |
|---|---|
| [INGREDIENTS.md](INGREDIENTS.md) | role of each letter in the d=8 and d=7 bonds; minimal ingredient list |
| [SIGNATURE.md](SIGNATURE.md) | involution lemma, mirror/offset/aligned corollaries, single-rail numerics |
| [D4_PORT.md](D4_PORT.md) | class definition, Lemmas 1–2, Propositions 3–4, ingredient table at d=4, smallest d, loopholes, qubits |
| [transfer.py](transfer.py) | generic leading-order two-carrier transfer and Fermi counter |
| [check_signature.py](check_signature.py) → [signature_checks.json](signature_checks.json) | lemma and single-rail checks (~1 min) |
| [composite_check.py](composite_check.py) → [composite_checks.json](composite_checks.json) | all composites of ≤4 carrier letters (seconds) |
| [one_traversal_letter.py](one_traversal_letter.py) | one vs two traversal letters (seconds) |
| [../candidates/walls_ab_pair_d4.py](../candidates/walls_ab_pair_d4.py) | literal d=4 port (control; expected c ∈ {1,2}) |

Reproduce: `OMP_NUM_THREADS=1 python3 <script>` from this folder; numpy only.
