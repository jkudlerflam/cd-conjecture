# Adversarial review: round 6 (extended objects with O(t) overlap cost, fermionic passing sign)

Status: WIP (adversary agent, Claude Opus 5.5, started 2026-12-11 11:24 UTC). Nothing here has had human review.
All scripts in this folder are my own and import nothing from teammates' code (candidate files are used only as data).

## Most serious open objections (read first)

*(No teammate claims committed yet at 11:30 UTC. Pre-registered tests below: any FINAL claim must survive them.)*

### Pre-registered objections (apply to any round-6 construction)

* **PR1 — label content must be a function of the configuration, or must be shown conserved by exact commutant.**
  If two objects overlap at O(t) cost, the overlap configurations are real low-energy states. At d = 4 a site holds
  2 bits. A site where two binary-letter objects overlap must hold both letters (2 bits) **and** whatever marks it as
  "overlap" rather than vacuum/wall/letter — there is no room. So either (a) letters are not both stored (information
  lost, labels not conserved), (b) overlap states coincide with some non-overlap configuration (label content not a
  function of the configuration: the same string parses as different label contents), or (c) passing is
  letter-by-letter with conserved letters, which is round 5's T1 trace-monoid class (≤ 3 passing labels). Any claim
  must say which, and pass an exact **product-basis Krylov test**: every connected component of the off-diagonal graph
  on small rings (several L, all seeds, PBC and OBC) has a single label content. Leading-order-only checks do not count.
* **PR2 — SU(n) is not available for free.** A soft-rod n-label gas with label-blind passing is SU(n) Hubbard/t-J-like
  and gives c = n. But the literal bond sees letters in the overlap region. Every letter-dependent overlap energy or
  passing amplitude breaks SU(n) to a subgroup and gives an n-component model with label-dependent V_ab, J_ab, which
  generically locks, orders or demixes. Required: the full matrix of effective pair energies and exchange amplitudes
  for **all** label pairs from the literal bond, and its spread relative to the label exchange scale.
* **PR3 — sign must be gauge-invariant.** "Fermionic passing sign" means a −1 on a closed cycle of the configuration
  graph (identical labels passing, or winding on a ring), not a sign of one off-diagonal element. O1's hypothesis is
  "all off-diagonal moves ≤ 0 in a label-blind gauge"; a label-dependent gauge (e.g. (−1)^{inv}) does not evade it
  (audit items 61, 70). Test on the literal configuration graph.
* **PR4 — finite density, all contents, several L.** Few-body binding/demixing (rounds 1–3, audit 42, 43, 58) hides at
  N = 2. Compare all label contents at the same N and L; report the lowest-energy content as L grows at fixed density.
* **PR5 — c estimates.** Even-L pairs only for Casimir (audit 9); Casimir returns Σ c_a v_a / v_min; small-L ring chord
  fits overestimate (own calibration: SU(4) swap L = 8 ring chord fit 3.73 vs 3; XX L = 12–14: 1.03); near-degenerate
  ground states inflate ring entanglement. With n labels and slow label velocities, c(n) growth needs L ≫ v_charge/v_label.
* **PR6 — family, not member; microscopic d.** What 16 × 16 bond changes with n? If the label set at fixed bond is
  unbounded (all words), then c must grow with *density/word length* at fixed bond, and the effective label velocity
  must not vanish faster than the IR scale accessible; state it.
* **PR7 — recalled literature.** 1D t-J: spin gap at low density near J/t ≈ 2–3, phase separation for J/t ≳ 3.2
  (recalled). SU(n) Hubbard with repulsion at incommensurate filling: c = n (recalled); at filling 1/n a Mott charge gap
  (c = n − 1) for n > 2 at any U > 0 is the generic expectation (recalled) — check fillings.

## Verdict key

stands / stands with correction / broken / not yet checkable.

## Toolkit

`adv6.py`: product-basis sectors by BFS (exact Krylov/fragmentation structure), sparse H, ring/open ED, entanglement
profile, chord fit. `selftest6.py`: XX ring L = 12/14 chord 1.034/1.028; SU(4) swap ring L = 8 chord 3.73 (true 3).

## Claim-by-claim review

(none yet)
