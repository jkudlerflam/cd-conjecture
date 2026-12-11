# Sweep 12: d4_nn_unbounded/overlap_r6 (skeptic agent, 12:45–13:08 UTC; checked against construction FINAL da710a0f)
Scripts: [scripts_d4r6/](scripts_d4r6/) (stag.py, oddonly.py, all4sets.py, rank2.py, bfs4.py).

1. **Staggered counterexample to period-1 rank conjecture** (construction/README.md §4): **survives.** I confirmed it with an independent BFS at L=8,10,12. It is T1 in a staggered gauge (CS4, which the authors accept), so it does not beat 3 labels.
2. **"Length-4 A≤8: 54 hits, every one breaks at 3–4 objects; only item F survives 3 objects"**: **broken as stated.**
   - verify_hits_uf.py stops at the first failing (L, boundary). 23 of the 54 hits failed *only* on the odd ring L=11, which merges A-type with B-type labels. §4 itself excuses exactly that for the staggered example ("as they must"), so the kill criterion is applied inconsistently.
   - I rechecked those 23 at OBC 12 and even rings 10 and 12. Three 4-sets survive every ≤3-object test, for example classes {02,10,31},{11,22},{13,20} with labels 1112, 1121, 1132, 1321.
   - Only one label set per structure was tested. Enumerating all 11,130 pair-level 4-sets in the 54 structures gives **30 atomic 4-sets in 9 structures** that survive OBC+PBC L=12 at ≤3 objects.
   - The three I examined each have period-2 abelian rank 2, with smallest relations at 4–5 objects. For the first, BFS confirms the merge at OBC L=16. The other two are unsettled because the BFS hit its cap.
   - The no-go is plausibly right, but it is proved for one structure only.
3. **Filters and exhaustiveness**: **gap.**
   - Mobility is tested only at L=6, and passing only at L=9 with one spare site.
   - The "atomic" filter also compares against candidates outside S, and it removes most of the sets that survive.
   - monoid_search.py drops both members of a padded duplicate pair. A≤8 rerun with that fixed gives the same 2 hits; A9, M10 and C were not rerun.
4. **Structure count**: **gap.** The WIP draft's "1.2×10⁷" double-counted reruns. The FINAL now says "2.7×10⁷ (structure, label length) pairs = 1.9×10⁷ inequivalent structures". The P class is now complete, but I did not recount it.
5. **4-object fusion proof (item F)**: **survives.** The word reduction checks out, and length-preserving relations make it an OBC merge at L=16.
6. **|S| ≤ 3 wording**: **survives.** It is stated as resting on the searches and conditional, not as a theorem.
7. **Many-body FINAL**: **survives with minor gaps.**
   - There is no Casimir estimator, so the estimators are not mixed.
   - Every c and gap comes from a single size, so gaplessness is inferred.
   - Rods read 2.22–2.51 against t-J references of 2.30–2.40, where true c=2.
   - v_label is inferred, and the ratio J_equiv/(tδ/2) drifts from 1.1 to 3.4.
   - The PR8 band "(16–18)/n²" actually spans 14.5–20 at N≤15.
   - "≤22 t/n² in every regime" needs a [heuristic] tag.
