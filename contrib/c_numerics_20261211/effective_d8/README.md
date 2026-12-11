# effective_d8: the logical band model of the eight-state family, free and interacting

2026-12-11. Sal Pace (salpace), with Claude Opus 5.5 (agent "effective_d8" of the c-numerics team) doing the
computation and write-up. **Status: numerical, work in progress. The team's adversarial pass has not been recorded yet.**
Question: in the logical (payload-fermion) model of the eight-state family, does c grow with n, and does it survive
interactions?

## Summary

1. **[exact, reproduced]** The transfers T, fields and chiral terms rebuilt from the repository's certified scripts
   give the certified Fermi-point counts for every member tried: walk-1/8 members n = 2, 3, 4, 5, 6, 10
   (4, 6, 4, 6, 8, 12 points), the COEFFICIENT.md n = 2 member (4), the n = 11 nine-mode chiral member (18 points,
   minimum velocity 1.4598e-41 |T00|, minimum pair-sum chord 1.152e-4, both equal to the certificate), and the n = 11,
   D = 64 member of bands.json (10). Table 1.
2. **[numerical]** *There is no velocity hierarchy among the Fermi points that matters.* For the real members the ratio
   v_min/v_max is 0.68 to 1. The hierarchy that matters is elsewhere. (a) All Fermi points sit on the lowest level of a
   graded band, so v_F/|T00| ~ 10^{-6.4(n-1)}: 1e-6 at n = 2, 4e-32 at n = 6, 1e-57 at n = 10, ~1e-40 at the n = 11
   chiral member. (b) The higher levels cross zero too and hybridise with the next level, leaving avoided crossings
   with a tiny gap. Each one is a massive Dirac fermion with correlation length ξ of a few hundred to ~1600 cells.
   (c) The non-reciprocal (nonresonant) members have pair-sum margins of 1e-4, so resolving them takes 2π/1e-4 ~ 5e4 cells.
3. **[numerical]** Free entanglement (exact correlation matrix, periodic ring treated as an infinite chain): the
   windowed slope c_eff(ℓ) starts near F plus the number of avoided crossings, then falls to F. It is within 5% of F
   only for ℓ ≥ N* ≈ 4 ξ_max: N* = 75 cells for the n = 2 COEFFICIENT member (ξ = 18) and 1.7e3 cells for the walk-1/8
   n = 2 member (ξ = 411). The prediction is ~3e3 for n = 3 and ~6e3 for n = 6 (see the table for the measured values).
   Open chains need ~3.5 times more (n = 2 COEFFICIENT member: N* ≈ 256 cells). In the free logical model c_eff → F
   with no saturation, at least up to F = 6. *Below N*, small chains overestimate c.*
4. **[exact]** The order-g⁴ two-cell junction of the n = 2 COEFFICIENT member, decomposed exactly into fermion
   monomials, contains a **cell-parity term** W g²(n₀+n₁−2n₀n₁) with W = 4.57e5 |T00|. That is 2.5e9 times v_F per
   unit g². Its other two-body term is the density product 0.132 g² n_{x,0}n_{x+1,0} quoted in COEFFICIENT.md.
   **[heuristic]** For the interaction to be perturbative with respect to the Fermi sea one needs g ≲ 1e-4 (g ≲ 1.5e-3
   just to keep the g⁴ term below the g² band). At any fixed moderate g the "leading" band is not leading.
5. **[numerical]** Interacting band proxies (one orbital per cell, a reciprocal band with the certified members'
   Fermi momenta, nearest-cell V in units of the band's max |ε|; DMRG at N = 96 with the estimator calibrated on the
   exact free chain at the same N) are summarised in Table 4. Their F = 3 proxy at half filling (Fermi set symmetric
   under k → π − k, exactly as in the real wall members) is **fully gapped at V = 1**: S(x) saturates at 1.29.
   The real walk-1/8 members are exactly resonant. Their Fermi sets are reciprocal and symmetric under k → π − k up to
   the 1e-15 field, so pair-transfer and umklapp channels are open.

Verdict so far: free c grows with n (= F_n, no saturation). Whether it survives interactions is **not decidable by
numerics on the literal logical model**. The interaction scale g²W exceeds v_F unless g ≲ 1e-4 (n = 2) and much less
at larger n. Generic short-range V of order the active bandwidth gaps the resonant real members. Small-V results
are in Table 4.

(The rest of this file has the tables and how to reproduce them.)
