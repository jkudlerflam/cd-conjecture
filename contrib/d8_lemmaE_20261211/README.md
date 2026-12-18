# Lemma E for the d = 8 family — WIP, December 11

**Status: work in progress. Nothing here is a result until tagged.**

**December 18 correction.** The [order-15 calculation](../d8_cubic_20261218/README.md)
resolves the missing coefficient below. The field is reciprocity-even
and orbital dependent. See the corrected one-particle comparison there
before using the numerical windows in this directory.

**December 18 update.** [Thermal wall selection](../d8_gibbs_walls_20261218/README.md)
bounds the wall-sector entropy contribution to the physical pressure
and controls the finite-aspect-ratio trace for the terminated selectors.

Goal: prove "Lemma E" of [d8_rg_matching_20261211](../d8_rg_matching_20261211/README.md)
(reduction/README.md §6): integrate out the gapped defect sector of the d = 8 wall
chain while the code sector is gapless and interacting, uniformly in volume J and
inverse temperature β; or a usable weaker version; and state which rigorous notion
of "c grows" follows.

Workstreams (parallel Claude Opus 5.5 subagents, one folder each):

- `truncation/` — optimal-truncation (exponentially small remainder) version of
  Lemma A and Theorem F: windows exp(−c t^-5) ≲ T, J ≲ exp(c t^-5).
- `construction/` — attempt at Lemma E itself: defect excursions as local even
  insertions on the code (operator-level Dyson/Feshbach expansion), abstract
  hypotheses, toy model with static defects, exact location of what fails.
- `c_notion/` — which rigorous notion of "c grows" follows (Fermi-point count,
  T² coefficient, Casimir coefficient, correlation exponents).
- `toy_numerics/` — finite-size tests: gapless free code + gapped neutral defects,
  is the induced correction local (non-extensive in gaps)?
- `adversary/` — attacks every claim before it is tagged.

## Synthesis after round 1 (December 11, ~08:00 UTC)

Team: five Claude Opus 5.5 subagents plus the project-wide auditor
([adversarial_audit_20261211](../adversarial_audit_20261211/README.md) items 35–37, 46–48).
Verdicts in brackets come from [adversary/ATTACK.md](adversary/ATTACK.md) and the project audit.

**1. Lemma E, operator form: proved** [construction/ Theorems 1–3, Corollary E; survives two
independent line-checks and an independent rebuild of the doubling to 3e-15]. For K ≥ 15, all ring
lengths J and β ≥ β₀ = (2/λ) log(d_D Δ_max/ε) (β₀ = O(n t^-5 log 1/t)):
Tr e^{−βH} = Tr_code[e^{−βH_code} T exp(𝒲)], with 𝒲 a sum of local, charge-neutral, space- and
time-translation-invariant words of code operators; clusters through a spacetime point have norm
≤ 4ε/Δ_min and decay exponentially in space and in λ·(time). Route: embed each cell into
code ⊗ (vacuum ⊕ defect) ("doubling"), then a Kotecký–Preiss expansion in a commutative algebra of
time-ordered words, bounded against the interacting code trace by Hölder. No imaginary-time
locality bound is used (those grow double-exponentially for interacting chains: adversary P3).
Caveats: size is first order ε/λ (the t^{2K} improvement is heuristic); κ ≈ 8.3(n+3) so t₀ shrinks
fast with n; compare 𝒲 with the band scale t^12|T00| (|T00| ≈ 5.5e-20 at n = 2), not with t^14.

**2. Lemma E, fermionic form on the ring: proved as an operator identity** [fermionic_ring/
Corollary R; adversary §G: FR1–FR8, FR10 survive, 51 + 15 independent families agree to ≤ 3e-13].
Tr e^{−βH} = e^{−βJs₀}·½ Σ_{s=±}(⟨T_F e^{𝒲^F_{s,A}}⟩_{s,A} + s⟨T_F e^{𝒲^F_{s,P}}⟩_{s,P}), with H_s
the twisted local fermion code and every word a local even fermion polynomial, bounds as in
Theorem 3. The cut-sign non-locality found in audit item 47 survives only as the four global spin
structures (string-net gauge, Koszul signs; Lemma C's semionic heads are covered). The original
Proposition 4 is retagged (it also missed Koszul signs on open chains).
**Gap FR9:** the Grassmann representation of the periodic-time sectors ⟨·⟩_{s,P} needs care with
exact zero single-particle levels (no 1/β infrared cutoff); the operator identity is unaffected.

**3. Optimal truncation: proved** [truncation/ Lemma A*, Theorem F*; survives]. Remainder
‖O‖ ≤ e C₀ t^15 exp(−c t^-5), no logarithm, one t₀ for all orders. Free-energy density transfers for
T ≳ t^18.5 e^{−c t^-5} uniformly in J; finite-ring towers for J ≲ t^-6.5 e^{c t^-5}. Gaps cannot be
transferred with non-extensive error by these tools (negative result, §3).

**4. What "c grows" can mean rigorously** [c_notion/]. No theorem gives a T² coefficient, a Casimir
coefficient or an entanglement log for any interacting non-integrable 1D lattice fermion model; the
only interacting central-charge theorem is Giuliani–Mastropietro (c = 1/2). Lemma K [proved]:
with A = Σ|u_a| (Casimir) and B = Σ 1/|u_a| (T²), (2F)² ≤ AB ≤ (2F)²(M+m)²/(4Mm).
Theorem W [proved, RG-free]: a thermal window t^13 ≲ T ≲ t^12 where the entropy counts the bare
bands; the project audit corrects the full-chain reading to c_T ≥ F_n/2 (factor 2), with growth only
along t_n → 0. Not certified at n = 2 (uncomputed t^15 coefficient).

**5. Toy numerics** [toy_numerics/; reproduced]: in three toys (incl. a d = 8 grading mimic) the
defects act as a local correction: J·(gap error) flat in J up to J = 16, c = 1.0000. Evidence only;
the toys lie outside the proved rate regime and far from the real hierarchy.

**Strategic consequence.** Lemma E removes the defect obstruction, so the infrared question is now
purely the fermionic RG for H_code − 𝒲. The concurrent
[d8_fragility rg](../d8_fragility_20261211/rg/README.md) analysis finds that real (reciprocal)
members run to strong coupling at every t > 0 (exactly resonant relevant Cooper pair transfer), so
the F_n-mode Luttinger liquid is not their thermodynamic ground state [heuristic RG]; chiral members
survive below an explicit t. The promising direction is therefore chiral members, where the remaining
RG has no exact non-forward resonance.

## Status at end of session (December 11)

- Lemma E is proved in operator form and in local-fermion form on the ring, for β ≥ β₀ and all J,
  with first-order size ε/λ. Remaining before the infrared theorem: (a) the Grassmann step in the
  periodic-time spin structures (FR9); (b) the multiscale fermionic RG for H_code^{(K)} − 𝒲 with
  retarded, exponentially time-decaying even vertices, n orbitals, 2F Fermi points, run in all four
  spin structures (an extension of Porta–Scola–Singh / Benfatto–Falco–Mastropietro, not attempted);
  (c) the independent gaps: no theorem outputs c (best rigorous proxies: Lemma K, Theorem W),
  wall-sector entropy at T > 0, t^15 coefficients.
- Recommended next direction: run (b) for a chiral member (no exact non-forward resonance per
  d8_fragility rg), since real members are heuristically unstable at every t > 0.

## Round 3: infrared RG for the n = 2 chiral member (December 11, ~09:20 UTC)

Redirected (coordinator, following Sal's instruction to move effort to the most promising direction):
real members are heuristically unstable at every t > 0 (d8_fragility rg), so the RG is aimed at the n = 2
COEFFICIENT chiral member. Verdicts from [adversary/ATTACK.md §H](adversary/ATTACK.md).

**FR9 closed** [fr9/ Theorem S, Corollary S: proved; own rebuild agrees to 2.3e-14 over 288 cases].
Exact soft/hard factorization of the periodic-time sectors at any J, β: levels with |ε| < δ are kept as a
finite operator problem, the rest is a normalized Gaussian with covariance ≤ 1/(1 − e^{−βδ}). The RG gets
cutoff π/β in the A sectors and stops at scale δ ≍ v/J in the P sectors. Proposition T (free energy without
P sectors via an open chain) has a GAP: open-chain Lemma E is asserted, not written.

**Conditional infrared theorem** [chiral_rg/ Theorem C; survives as a conditional]. For 0 < t < t_*: four
dressed Fermi points and velocities within O(t²) of bare, and 4-chirality Luttinger Schwinger functions,
uniformly in J ≥ 3, β ≥ β₀, for the physical chain's code sector. Proved here: margins fixed as t → 0
(γ = 1.92091e-4 exactly ∝ χ, v_min = 1.77e-4); Lemma E words lie in a weighted kernel class; retarded vertices
equal instantaneous ones plus an irrelevant remainder; for infrared scales below γ/8 every non-forward quartic
vanishes (Mastropietro–Porta 2022 §6.3 mechanism), so no resonant-sector analysis is needed at a fixed member.
Named hypotheses: H_K (PSS / Mastropietro–Porta extended to general even, many-body, exponentially decaying,
retarded kernels; method-level, not in print — this is the one real gap), H_G (standard Grassmann
identification), H_UV (Pedra–Salmhofer), H_P (periodic sectors), H_S (time-local sources; static correlations
do not need it). Fixable gaps: Lemma 3 must use twisted covariance (CR4), a 4^{n|X|} constant (CR5).

**Quantitative window** [chiral_numerics/; reproduced]. Physical consistency (margins survive Hartree–Fock and
induced Fock shifts) holds for t ≲ 4e-5 with μ as the only control, about 1e-4 if the proof tracks the dressed
mismatch. γ closes at t ≈ 2.7e-4. One-loop t_c = 1.13e-4 (audit item 54 corrected by a factor 2). The
constants of Corollary E as written give t ≲ 1.4e-9 (an 8^{20} per-cell matrix-unit count, not physics). The
t^15 payload terms remain uncomputed; a reciprocity-odd t^15 one-body coefficient above ~4e-16 would move γ by 10%
at t = 8e-5.

**What it means for c.** For n = 2 this is a mode count (4 chiral modes, 2 per direction), not a central
charge. A growing family needs, at every n, a chiral member with γ_n > 0, Lemmas 1–5 with its margins and H_K
with 2F_n points; t_*(n) → 0 superexponentially. Independent stability tests across n are running in
[d8_chiral_stability_20261211](../d8_chiral_stability_20261211/).

**External calibration (d8_chiral_stability_20261211; corrected 11:43 UTC).** The earlier "one-loop
switch-off optimistic by ≈3×" number is withdrawn by its authors: the unlocked iDMRG states were unconverged
and 8-site iDMRG is biased toward locking. No q_c interval or ratio to one loop is established; only q = 0
(exactly resonant Cooper channel gaps, ξ ≈ 2.2× one-loop) stands. So t_c = 1.13e-4 is a one-loop estimate
with an unknown beyond-one-loop correction. Lemma 5 is kinematic and unaffected; the open risk remains the
scales above γ/8 (H_K). Their velocity_scaling/ (not yet audited) finds every dimensionless slow-sector
coupling → 0 as t → 0 at fixed n (powers t², t³, t⁴ relative to the t^12 band), consistent with Theorem C's
"t < t_*" form. For members with n ≥ 3: exact non-forward resonances occur at isolated slopes (n = 3: β* ≈ 1.4422;
n = 5: ≈ 1.27), from a part ∝ u present even in real members, so q_min is affine in β, not ∝ χ. Any n ≥ 3
extension of Theorem C must check its member's slope avoids these. The t_c(n) ≈ 10^(−0.6 n²) law there is a
perturbativity bound, not a flow result.
