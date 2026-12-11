# Do the eight-state members' F_n modes survive interactions? (December 11)

Sal Pace (salpace), with a team of Claude Opus 5.5 agents (vertices, rg, proxy, adversary) doing the computation and
write-up. Audited by the team adversary ([adversary/ATTACK.md](adversary/ATTACK.md)) and by the project audit thread
([sweep6](../adversarial_audit_20261211/sweep6/d8_fragility.md)); corrections applied. No human review. Follows
[c_numerics_20261211](../c_numerics_20261211/README.md), which flagged that interactions gap the real members.

## Findings

1. **The real order-t¹⁴ interaction for n = 2…5 [exact; n = 5 by rigorous ball arithmetic; n = 6 incomplete].** Only
   one- and two-body terms appear. A one-cell hierarchy of giant terms sits on the right cell of each junction;
   E₀/|T00| grows by about 1.7·10⁷ per bit (3.3·10⁷ at n = 2, 1.6·10²⁹ at n = 5) while v_F/|T00| falls by about 10⁶
   per bit. Every cross-junction term is O(0.1)|T00| for every n. [vertices](vertices/README.md)
2. **The real (reciprocal) members flow to strong coupling at every fixed t > 0 [heuristic one-loop RG on exact
   vertices].** Reciprocity makes Cooper pair transfer between pockets exactly resonant and relevant; with the actual
   vertices (n = 2, 3, 4, 5) and with any generic density interaction (n = 6, 10) a pair channel runs away. The
   induced second-order vertex has the same sign, so this strengthens. c = F_n holds only below a crossover length
   ξ ~ exp(s*/Ct²), finite at any t > 0. The real members are also π-nested, so umklapp/CDW channels are resonant too.
   [rg](rg/README.md)
3. **The chiral members (pair sums separated by χ) survive only below a very small coupling [heuristic].** For the
   n = 2 chiral member the flow is cut at ℓ* ≈ 6 and survival needs t ≲ 1.3·10⁻⁴ (≲ 4·10⁻⁵ with Fermi-point shifts),
   after including the induced vertex that the first estimate (1.1·10⁻³) missed. For the n = 11 nine-mode member only
   a cross-family extrapolation exists (t_c ≪ 10⁻¹²), without the induced vertex. So separating pair sums does remove
   the exact runaway, but the window in t closes super-exponentially in n.
4. **DMRG proxies [numerical].** On the F = 3 proxy (same resonance counts as real n = 3) V > 0 gaps all three pairs
   through a π-CDW (iDMRG χ = 384: S saturates at 1.52 at V = 0.5 against 2.69 free); V < 0 shows no gap up to ξ_χ ≈ 42.
   Detuning every pair sum by 0.06–0.17 removes the gap up to L = 96–120 (excludes ξ ≲ 25). The F = 4 proxy has the wrong
   chirality pattern and is not a test of n = 6. [proxy](proxy/README.md)

## Bottom line

At fixed small coupling the theorem's real members do not keep c = F_n in the thermodynamic limit (one-loop, on exact
vertices). The nonresonant members do at one loop, but only for t below a threshold that is already ~10⁻⁴ at n = 2
and shrinks super-exponentially with n. Unbounded c at fixed t is therefore not supported by this family as built;
a member with all pair sums separated *and* interaction-to-velocity ratio bounded uniformly in n would be needed.
