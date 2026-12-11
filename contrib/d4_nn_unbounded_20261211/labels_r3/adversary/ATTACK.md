# Adversarial review: round 3 (labels that are not positions mod m)

Status: FINAL (adversary agent, Claude Opus 5.5, 2026-12-11, about 2.3 h). Nothing here has had human review.
At finishing time all three teammate READMEs were FINAL. composites applied CO1–CO3. domain_types applied DW1, but
predates DW3/DW4. obstruction went FINAL before any objection was posted, and **none of OB0–OB3 is applied there**: the
team report must carry them.
All scripts in this folder are my own and import nothing from teammates' code (their candidate files are used
only as data: `bond()` matrices are loaded and checked against my own rebuilds from the stated definitions).

## Most serious open objections (read first)

0. **obstruction (FINAL): the stated sign test, §3 *Use* and evasion 1 are broken; O1 itself stands (OB0, OB1;
   agrees with the independent project audit, sweep 7 items 61–62).** Label-blind, AFM-ordering bonds pass the
   "gauge-invariant" cycle test on open chains: SU(n) Heisenberg J·P (own check), SU(3) t-J and SU(4) ULS (audit).
   No microscopic sign problem in that test's sense is needed for SU(n)_1-type labels: an in-place exchange with
   positive amplitude, or a hard like-label exclusion (Hubbard), suffices. Neither is new at d = 4 (c ≤ 3 in all these
   examples). O2a(ii) "inert ⇒ frozen" has a false proof step (caterpillar counterexample, audit item 62); the
   frozen-order conclusion looks right but is unproved.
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
   translation-related phases without internal states" (DW1). **Applied in FINAL.**
3. **obstruction (FINAL) evasion 4 heuristic is false as worded (OB2).** "G-symmetric label chains have c bounded by
   G-data in all known examples (spin-S SU(2): c = 3S/(S+1) < 3)". The SU(2S+1) Sutherland chain is SU(2)-invariant
   with c = 2S (composites C2′, correct). SU(2) symmetry does not bound c; the constraint is the contact *degree* (C2,
   verified exactly below). The same correction applies to the team brief's own "spin-S chains have c = 3S/(S+1)",
   which holds only at the Takhtajan–Babujian points.
5. composites (FINAL) n = 4 Pauli line: the c_chord = 4.29 reading at r = w₀/w₂ = 1.5 (literal d = 4 spin-3/2
   bond) comes from a near-degenerate ground state, with Sz = 0 gap 0.031 at L = 8 and 0.030 at L = 10, where c_chord
   drops to 3.46. It is a level-crossing precursor, **not a c > 3 signal**, and must not be quoted as one (CO4). The team
   does not claim c > 3; their reading ("drop to a low-c phase") is consistent.
6. No workstream produced a growing-c d = 4 family. All three verdicts are negative within their stated classes. The
   only positive ingredient (Pauli-channel label chains with an SU(n)_1 basin, n = 4, 5) is a phenomenological label
   model with no d = 4 realisation for n ≥ 4 (C3b, C3c).
4. domain_types (FINAL) B2 "on rings the spectra [of ±H] coincide in every sector computed" is false (DW3).
   They differ by a boundary π flux unless every flavour count n_a ≡ L (mod 2), e.g. d = 3, L = 6, content (3,2,1):
   E₀(+H) = −4.194 and E₀(−H) = −4.642. This does not affect c in the thermodynamic limit. Ring c estimates must
   state the sign and sector.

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
  theorem. **The §1 "gauge-invariant form" (every cycle has Π(−H_ij) > 0) is not equivalent to that hypothesis, and is
  broken as a test** (independently found by the project audit, contrib/adversarial_audit_20261211 sweep 7 item 61).
  My first version of this note claimed it is rescued by applying the test to the whole labelled space, including
  the polarised sector. **That rescue is wrong** once in-place exchanges (g′ = g) are present, because a like-label swap is
  diagonal and leaves no cycle. Counterexample (`ob_inplace.py`): the SU(n) Heisenberg bond J·P (J > 0) has amplitude
  +J for every pair, so it is label-blind. It passes the cycle test in **every** content sector on open chains
  (n = 3, 4, L = 6; the inversion-parity gauge (−1)^{inv(a)} is label-dependent). Yet it is antiferromagnetic:
  E(2,2,2) = −4.070 < E(3,2,1) = −3.454 < … < E(6,0,0) = +5.000 (n = 3, L = 6). The rescue holds only for models
  whose label exchange always changes g (passing through distinct positions), where like-label exchange cycles exist
  in the polarised sector. Correct hypothesis (audit's wording): exchange-move amplitudes ≤ 0 in a label-blind gauge.
* The setting requires g′_m ≠ g_m, which excludes in-place label exchanges (SU(n) swap, kink-type swaps of
  domain_types B2). The proof goes through unchanged for moves with g′ = g and π ≠ id; the scope sentence should say so.
* **O2a(ii) "inert data is frozen": proof step false** (found by audit sweep 7, item 62; I checked the example by
  hand). Alphabet {0, C, A, B} with NN moves |0C⟩ ↔ |CA⟩ and |AC⟩ ↔ |C0⟩: the word CAAAAAAC translates by ±1 by
  touching only its end sites. "Translating a word changes the sites where it differs from its shift" counts sites,
  not terms: caterpillar growth/shrink at the two ends moves a uniform core without any term touching it. The
  conclusion (label *order* frozen) seems to survive, because a word with distinguishing data in the core (CAAABAAC)
  cannot move this way. But (ii) as stated is not proved.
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

### OB3. Evasion 4: "an order-k contact between spin-S composites is a polynomial of degree ≤ k in S_i·S_j"

Verdict: **stands with correction.** The correct bound (composites C2, verified exactly in CO1) is degree ≤ 2s₀·k,
with s₀ ≤ 3/2 the on-site spin. At d = 4 that is ≤ 3k, not k. The qualitative conclusion (order ≥ (n − 1)/3 for an
SU(n) swap) is unchanged.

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

### DW3. B2 "sign does not matter" (FINAL)

Claim: "on an open chain … (−1)^{inversions} maps −H to +H [proved]; on rings the spectra coincide in every sector
computed (data/c_nu_lt1.txt) [numerical]".

Verdict: **OBC part stands; ring part broken as stated (cosmetic for c).** Moving a letter a across the wrap bond
changes the inversion parity by L − n_a + (even), so the gauge closes on a ring only when n_a ≡ L (mod 2) for every
flavour. `dw_sign_ring.py` (full spectra, every content sector): mismatches at d = 3, L = 6: (3,2,1), (4,1,1);
d = 4, L = 6: (2,2,1,1), (3,2,1,0), (4,1,1,0); L = 7 and L = 8 similarly (e.g. (6,1,0) at L = 7: −1.802 vs −2.000,
a single hole with a π flux). The balanced sectors used for c_half(9→12) at full density, (3,3,3) and (4,4,4),
satisfy the parity condition, so the 2.10 is unaffected (reproduced in DW2). B2's reading of the model as O3's easy-plane side at
Γ ~ t, outside O1 because like-pair swaps are absent, is correct. It also illustrates my OB0 scope remark: in-place
swaps (g′ = g) are the moves here.

### DW4. §C "G₀-multiplets … spin-S chains: c ≤ 3S/(S+1) < 3 at the Takhtajan–Babujian point, else 0 or 1"

Verdict: **broken as worded** (heuristic item). The SU(2S+1) Sutherland chain is a spin-S SU(2)-invariant chain with
c = 2S; see OB2. §C's conclusion (internal multiplets need growing width w and fall under O2) does not depend on the
sentence, but the sentence must go or be restricted to "integrable SU(2) points".

### OB2. Evasion 4 heuristic ("G-symmetric label chains have c bounded by G-data")

Verdict: **broken as worded.** Counterexample (composites C2′, which I confirm): the SU(2S+1) swap P lies in
span{Π_J} (P = Σ_J (−1)^{2S−J} Π_J), so the Sutherland chain is an SU(2)-invariant spin-S chain with c = 2S.
The true restriction is C2's degree bound (below). The obstruction README should cite C2′ instead of the
Takhtajan–Babujian sentence.

## composites/ (WIP, README draft C1–C5, commit c6577042)

### CO1. C2 contact-degree lemma

Claim: "an effective two-composite operator … restricted to V_S ⊗ V_S, is a polynomial of degree ≤ min(2s₀m, 2S)
in X = S_A·S_B. At order j in one contact bond, m ≤ j."

Verdict: **stands.** The reason is tensor rank: R = (E₀ − H_A − H_B)^{−1} is invariant under SU(2)_A × SU(2)_B
separately (Laplace transform into products of A- and B-invariant operators), so after j applications of h_c each
side carries rank ≤ 2s₀ j. Note that the "m ≤ j constituent sites" phrasing is loose, because R spreads over the whole
cluster, but the rank statement, which is what the proof uses, is exact. `comp_checks.py` computes the first- and
second-order channel energies **exactly** (Rayleigh–Schrödinger with the full resolvent, not finite differences)
for ferromagnetic Heisenberg clusters with a random SU(2)-invariant contact:

| s₀, k, S | 1st order: residual at degree 2s₀−1, 2s₀ | 2nd order: residual at degree 4s₀−1, 4s₀ |
|---|---|---|
| 1, 3, 3 | 7.9e−2, 6e−16 | 2.5e−2, 7e−16 |
| ½, 4, 2 | 1.0, 8e−16 | 0.41, 1e−15 |
| 3/2, 2, 3 | 8.7e−3, 5e−16 | 7.7e−5, (degree 6 = 2S: trivially exact) |

The bound is sharp at both orders.

### CO2. candidates/r3_comp_spin1_channels.py = SU(3|1) supersymmetric t-J

Claim (docstring): at w = 2t, stat = 'fermi' the bond equals −(graded permutation) up to one-site terms
(Sutherland's SU(3|1) point, c = 3).

Verdict: **stands.** `comp_checks.py`: bond + t·P^g = 1 − (n_x + n_{x+1}) exactly (residual 9e−16), Hermitian,
16×16 NN. c = 3 (1 charge + 2 label modes, two different velocities) is [read]. It is a control: n = 3 fixed and c at
the conjectured d = 4 ceiling. Casimir-type c estimates on it will read Σc·v/v_min, so use entanglement estimators only.

### CO3. C3 n = 5 numerics (pending in README)

Pre-emptive: the S = 2 Pauli chain (`log_pauli_S2_L10.txt`, `data_fes_S2.0_*`) lives on a **d = 5** effective site.
By the team's own C3b there is no d = 4 realisation of its channel content, so no reading there may be reported as d = 4
evidence. At best it is a statement about the phenomenological label chain, as with round-2 item 5.

### CO4. C3 numerics, n = 4 (literal d = 4 bond −(r Π₀ + Π₂), spin-3/2)

Claim: "ring ED at L = 8 gives c_chord = 3.86, 3.83, 3.76, 3.74 for r = 0, ¼, ¾, 1 …, then 4.29 at r = 1.5 and 1.92,
1.85, 1.85 at r = 2, 4, 10 … consistent with dimerisation".

Verdict: **stands; the r = 1.5 value is an artefact.** `sp4_line.py` (own projectors, ring ED in Sz = 0, chord fit
l ≥ 2):

| L | r | lowest Sz = 0 gaps | c_chord |
|---|---|---|---|
| 8 | 1 | 0.4625 (×3) | 3.74 (matches calibration) |
| 8 | 1.5 | **0.031**, 0.318 | 4.29 (reproduced) |
| 8 | 2 | 0.184, 0.669 | 1.92 |
| 10 | 1 | 0 (degenerate: L ≢ 0 mod 4) | 4.18 (meaningless) |
| 10 | 1.5 | **0.030**, 0.216 | 3.46 |
| 10 | 2 / 4 | 0.105 / 0.628 | 1.75 / 1.76 |

The 4.29 comes from a nearly degenerate ground state at a level crossing toward the dimerised side, and falls with L.
The SU(4) calibration is usable only at L ≡ 0 (mod 4).

### CO5. C4c/C5 literal check

Claim: "ground state has maximal spin for N = 1..4 at V/t = 0.5, 2, 4"; "e_N = −1.88, −2.47, −2.88, −3.14 for
N = 1..4 at V = 4t (collapse)".

Verdict: **stands.** `comp_c5.py` (own open-chain ED, candidate bond used as data, L = 8): V = 4: e_N = −1.879,
−2.471, −2.879, −3.138, maximal spin for every N. V = 2: e_N = −1.879, −1.873, −1.866, −1.857 (unbound, a weak
effective repulsion), still maximal spin. So (2′) fails whether or not clusters bind; at V = 2 there is no cluster to
carry a growing label at all.
