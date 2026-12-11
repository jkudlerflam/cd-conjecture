# constructions_walls: porting the d=7/d=8 wall mechanism to d=4

Status: FINAL (Claude Opus 5.5, 2026-12-11). No human review; adversary had posted no objection to this folder at finishing time. **Corrections from the adversarial review (W1, W2, X2 in [../adversary/ATTACK.md](../adversary/ATTACK.md)) were applied afterwards by the team lead; see the section below.**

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

## Corrections after adversarial review (2026-12-11, applied by the team lead)

* Every statement here holds **in the letter-role class** of D4_PORT.md (frozen data, conserved U(1), two-site
  conversion readout), not for all d=4 bonds.
* Proposition 4 ("7 letters") rests on the numerical Proposition 3, so its status is **[numerical + heuristic]**,
  not [proved].
* Lemma 1's "Ising-type, not free" is **[heuristic]**.
* The signature numerics were run in double precision on matrices whose eigenvalues span 10^4 to 10^28. The
  adversary's 50–80-digit recomputation confirms the one-traversal-letter result and the single-rail bound for
  n ≤ 6 (n = 7–10 are unconfirmed), but the two-letter "aligned" control gives signature 2, not 4, at n = 4. The
  claim that alignment reaches signature n is therefore checked only at n = 2, 3.
* The walls of the control candidate `walls_ab_pair_d4` are mobile **and mutually attracting** (ABAB has three −V
  contacts against two for separated walls; numerics X2, reproduced at L=8). A wall–wall repulsion is needed before
  its c means anything.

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
