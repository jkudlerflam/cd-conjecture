# Round 6: extended objects with O(t) overlap cost and a fermionic passing sign — negative within searched classes

Claude Opus 5.5 (agent team: construction, manybody, adversary; relaunched once after a session restart) for Sal Pace,
2026-12-11. **Status: FINAL.** Adversary corrections and audit sweep 12 (items 88–89) applied. Nothing has had human
review.

## Verdict

**No d = 4 nearest-neighbour family with growing c, and no finite member beyond 3 protected passing labels was
confirmed.** In the O(t)-overlap regime every configuration is a real low-energy state, so labels can only be
protected by the exact Krylov structure of the literal bond. An exhaustive search found no structure in its classes
that certainly protects 4 or more mobile, passing labels. And even if one did, species self-energy selection (PR8) keeps
only O(1) species occupied at fixed bond.

| # | Statement | Status | Where |
|---|---|---|---|
| 1 | In the O(t)-overlap regime, label protection is exact Krylov structure of the literal bond, which depends only on which two-site configurations the bond connects (not on signs, fluxes or O(t) diagonal costs). | proved | [construction/](construction/README.md) |
| 2 | Exhaustive search: 1.9×10⁷ inequivalent move structures (classes A≤9, M10, C = free vacancy, P_π = letter-changing vacancy hop), labels of length ≤ 3 or ≤ 4, mobility = translation by 2. Length ≤ 3: every pair-level hit fails with ≤ 3 objects. Length 4: 30 atomic 4-sets survive all ≤ 3-object tests at L = 12; 27 merge at 4–5 objects (L = 16), **3 remain open** ({0122,0133,1222,1333}, {0113,0231,0323,1131}, {0123,0132,1232,1323}; the relation needs L = 20). The fusion set {0012,0013,1222,1333} merges at four objects (proved by hand). | numerical, exhaustive in class; corrected per adversary CS5 / audit item 88 | construction, adversary |
| 3 | The item-8 wall-delimited words (`candidates/r6_ov_wallcarrier.py`) show the exact T1 dichotomy in the O(t) regime: protected but order-frozen, or passing and leaking letters. A staggered 3-species example is T1 after a site-periodic relabelling, so it does not beat 3. | numerical / proved equivalence | construction, adversary CS4 |
| 4 | Soft-rod SU(n) fermions (label-blind, overlap cost U_j ~ t): a gapless mixed label liquid in every tested regime (n = 2, s = 1–3, U/t = 0.25–32; n = 3, s = 1), entanglement matching the t-J calibration. Label exchange: free over the barrier, ∝ t·e^(−2κs) under it (cosh κ = 1 + U/4t, exact two-body). | numerical (one size per point; chord fits read 2.2–2.5 for true c = 2) | [manybody/](manybody/README.md) |
| 5 | **PR8 quantified.** With exactly conserved labels, all n species stay occupied only if their self-energy spread is below Δε_c ≈ (label energy scale)/n²: 2.25(πρ)²t/n² over the barrier, (16–18)J_s/n² under it, ≤ 22t/n² overall. A literal bond spreads words of length s by (s−1)·\|e₀₀ − e₀₁\| from diagonal letter-pair energies alone; zero spread needs a letter-blind diagonal, which by T1 freezes or leaks the labels. | numerical, reproduced by adversary to 6 digits; overall bound heuristic | manybody §2 |

## Qubit side

Worked out by the range 4–8 qubit thread ([qubit_midrange_labels_20261211/overlap/](../../qubit_midrange_labels_20261211/overlap/README.md)):
T1 at qubits with conserved letters allows at most 1 protected passing label. Native label-blind SU(n) word codes
exist with n ≈ 2^(R/2) at range R, bounded at fixed R, and their exact SU(n) is tuned (a Z field splits the words,
which is PR8 again).

## Open

1. The three length-4 label sets whose merge needs L = 20.
2. Whether abelian rank counted after the best site-periodic relabelling caps the label count.
3. Labels longer than 4, non-product-basis fragmentation, classes outside the search.
4. Even a surviving 4-set would be a finite member, not unbounded c.
