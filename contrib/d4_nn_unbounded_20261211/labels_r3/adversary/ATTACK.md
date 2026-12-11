# Adversarial review: round 3 (labels that are not positions mod m)

Status: WIP. Adversary agent, Claude Opus 5.5, 2026-12-11. Nothing here has had human review.
All scripts in this folder are my own and import nothing from teammates' code (their candidate files are used
only as data: `bond()` matrices are loaded and checked against my own rebuilds from the stated definitions).

## Most serious open objections (read first)

1. **obstruction (FINAL) evasion 1 mislabels the d = 4 Hubbard encoding, and the evasion list misses one route (OB1).**
   The d = 4 NN Hubbard bond {0, ↑, ↓, ↑↓} with local Jordan–Wigner signs is *sign-free* on every open chain
   (gauge-invariant cycle test passes in every (N↑, N↓) sector, L = 4–6), yet its labels are antiferromagnetic
   (L = 6, N = 4: E(2,2) = −4.528 < E(3,1) = −4.123 < E(4,0) = −3.049). There is no conflict with O1, because the
   labelled space is not g × [n]^N: like labels cannot share a site (Pauli). That is a **label-dependent configuration
   space (hard like-label exclusion)**, which is neither evasion 1 (no π flux exists in the polarised sector) nor
   bounded by O2b, whose estimate is in ‖h_c‖ and is vacuous for an infinite like-contact energy. Required: drop
   Hubbard as an instance of evasion 1 (in strict 1D, on-site "fermionic passing" *is* Pauli exclusion), and add
   "label-dependent configuration space / hard exclusions" to the evasion list. Its visibility cost is a counting one:
   the overlap region must resolve pairs of labels, so its dimension is ≥ n(n−1)/2 and the object must grow like
   log₄ n. That is evasion 7 again, but the route is sign-free, so O1′'s "needs a microscopic sign problem"
   (§3 *Use*) is not a necessary condition for AFM-type labels.
2. **domain_types (WIP) verdict sentence overstates.** "Wall-type labels give no growing label set at fixed d = 4 NN"
   rests on A1 (proved, but only for phases related by an on-site symmetry of the microscopic bond), A2 (proved only
   for one-object-per-period orders), A3 and C (heuristic). The team's own §D leaves "walls with zero modes" and
   effective-model / non-on-site symmetries open. The headline must carry "for walls between symmetry- or
   translation-related phases without internal states" (DW1).

## Verdict key

stands / stands with correction / broken / not yet checkable.

## Standing checklist (rounds 1–2, applied to every claim)

1. Microscopic d = 4: count every physical state; blocked or encoded d is not microscopic d.
2. Every term NN on the d = 4 chain (one 16×16 bond, translation invariant, Hermitian).
3. Family vs member: couplings fixed before L → ∞; how they scale with n; growing multiplet dimension ≠ growing c
   (spin-S SU(2): c = 3S/(S+1) < 3).
4. Label motion: conserved label order ⇒ zero label velocity; exchange order vs label-diagonal energy.
5. Demixing / binding: all label contents at the same N, at finite density, at several L.
6. Locking cosines and umklapp allowed by exact symmetries.
7. Velocities: Casimir c reads Σ c·v / v_min.
8. Effective models: compare with literal ED at ≥ 2 values of the small parameter; next order must not restore
   like-label preference.
9. Coefficient hierarchies hidden in notation; count real parameters; max/min ratio.
10. No-go theorems: hypotheses written out; counterexamples just outside them (rounds 1–2, sibling threads).

---------------------------------------------------------------------------------------------------------------------

## obstruction/ (FINAL at first read, commit 6fe0ca28)

### OB0. O1 (lattice Eisenberg–Lieb), O1′ (Feshbach stoquasticity), O2a/b, O3

Claims (obstruction/README.md table): O1 proved; O1′ proved; O2a, O2b proved; O3 proved/heuristic.

Verdict: **O1, O1′, O2a(iii), O2b stand** (proofs re-derived line by line). Notes, none fatal:
* O1 proof: the Cauchy–Schwarz step needs the sign gauge to be **label-blind** (s(g, κ∘a)), as stated in the
  theorem. The §1 "gauge-invariant form" (every cycle has Π(−H_ij) > 0) is equivalent to a blind gauge only when it is
  applied to the whole labelled space including the polarised sector. Applied inside one content sector it is false
  as a test: fermions with label-blind amplitudes pass it in the all-distinct sector (1,1,…,1) (any closed cycle
  there is an even permutation), and their own check shows E(1,1,1) < E(3,0,0). Wording fix only.
* The setting requires g′_m ≠ g_m, which excludes in-place label exchanges (SU(n) swap, kink-type swaps of
  domain_types B2). The proof goes through unchanged for moves with g′ = g and π ≠ id; the scope sentence should say so.
* O1′: correct (Z-matrix inverse ≥ 0). The SW-order-3 non-stoquasticity comes from diagonal QVQ insertions that the
  Brillouin–Wigner resummation puts into denominators, so it is a truncation artefact. Correctly stated.
* O2b: the packing constant is right (δ-separated points in a 2D²-dimensional product of unit balls:
  ≤ (1 + 2/δ)^{2D²} ≤ (3/δ)^{2D²}; |tr[(X⊗Y)h]| ≤ ‖h‖‖X‖₁‖Y‖₁). It is a bound in ‖h_c‖, so it says nothing about
  hard (order-0) exclusions; see OB1.
* O3 "every pair needs Γ_ab > 0": necessary, not sufficient. Mixing of n ≥ 3 labels at first order needs the
  quadratic form −½ vᵀΓv > 0 on Σv = 0 (conditional negative definiteness of Γ). Example Γ₁₂ = Γ₂₃ = 1, Γ₁₃ = 10 has all
  Γ > 0 and is unstable along v = (1, −2, 1). This only strengthens O3.

### OB1. Evasion 1 and §3 "Use": Hubbard is not a π-flux example; hard exclusions are a missing evasion

Claim (evasion 1): "Composites of j microscopic fermions have mutual exchange sign (−1)^{jj′} … A d = 4 chain can
host them locally, e.g. a Hubbard-type {0, ↑, ↓, ↑↓} site encoding is local at NN." §3 *Use*: "Any route through O1
therefore needs a microscopic sign problem (evasion 1) or κ-breaking (evasion 2)."

Verdict: **stands with correction.** The dichotomy in *Use* is formally true, but the Hubbard example belongs to neither
of the routes as described, and the evasion list lacks it.

Evidence (`hubbard_sign.py`, my own JW construction of the d = 4 bond −t Σ_σ(c†c + h.c.) + (U/2)(n↑n↓ + n↑n↓), U = 4,
BFS sign-gauge search on the configuration graph):

| L | (N↑,N↓) | OBC sign-free | ring sign-free |
|---|---|---|---|
| 4–6 | (1,1), (2,1), (2,2), (3,2) | yes, all | only (2,2) (others carry a boundary flux) |

Content sectors, L = 6, N = 4, OBC: E(4,0) = −3.049, E(3,1) = −4.123, E(2,2) = −4.528 (Lieb–Mattis order, the
opposite of the O1 conclusion). The reason is that like labels can never share a site, so the polarised sector has
no exchange cycles at all and the configuration space is label-dependent. In 1D, "fermionic passing" through a
shared site is the same thing as a hard like-label exclusion. A true π flux in the sense of evasion 1 needs like
objects that *can* pass (a second channel, as in their ladder check). Consequences for the write-up:
(a) drop Hubbard from evasion 1 or say that it realises the exclusion route;
(b) add "label-dependent configuration space (hard exclusion of like labels in the passing region)" as an evasion.
It is sign-free and outside O2b's ‖h_c‖ bound. Its cost is that the passing region has to host an antisymmetric
pair of labels, dimension ≥ n(n−1)/2, so its size grows like log₄ n (evasion 7);
(c) the necessary-condition reading "by O1′ the bond must be non-stoquastic in every product basis" is not
necessary for SU(n)_1-type labels (SU(n) Hubbard in 1D is sign-free on OBC for every n, with the species-ordered JW
gauge).

## domain_types/ (WIP, draft verdict, commit 34de3760)

### DW1. Verdict sentence and A1

Claim: "Wall-type labels give no growing label set at fixed d = 4 NN."

Verdict: **stands with correction (scope).**
* A1 (Milnor bound 2·3³¹ on components of Sym(h)): the bound is correctly quoted (m = 32 real variables, degree 2).
  But the last two sentences of the A1 proof (a broken continuous symmetry means "walls not topologically protected")
  are heuristic and sit inside a [proved] item. A1 also covers only on-site symmetries of the microscopic bond.
  Emergent symmetries of an order-k effective model (whose site dimension grows) and MPO or non-invertible
  symmetries are named in A3 as uncovered, so the headline cannot say "no growing label set" without the class.
* A2 for translation-related phases: besides "pass needs range > ⌊q/2⌋", the obvious alternative is passing by
  single-site steps, which goes through intermediate kink types (s₁ + δ, s₂ − δ) (B1). If those are degenerate, the
  types are not conserved. Either way it is negative, but A2 should say that the multi-step route destroys
  the label rather than being forbidden.
* A3 dimension 254: subtracting the 15 telescoping directions (a⊗1 − 1⊗a) gives 239. Cosmetic.

### DW2. B2/B3 numerics: reproduced

Own rebuild (`dw_potts_check.py`, `dw_shift_c.py`; kink variables at full density, ring ED, no teammate code):
* Potts frustrated sign, ring E₀ = −L exactly. Ground degeneracy q = 4: 1, 6, 2, 7, 3, 8 (L = 3..8; full diagonalisation;
  Lanczos with k = 12 under-counts to 6 at L = 8, a warning for anyone using eigsh on these multiplets). q = 5: 14, 51,
  119, 326 (L = 3..6). **Matches.**
* Shift kinks q = 4, frustrated sign (= 3-flavour XY-anisotropic SU(3) chain): ground state in the balanced sector
  at L = 6, 9 (all contents compared). c_half(9→12) = 2.100, c(6→12) = 1.970. **Matches 2.10.** At d = 4 this is the
  Δ = 0 anisotropic SU(4)/SU(3) family already scored by the starting-points thread, so it is not new.
