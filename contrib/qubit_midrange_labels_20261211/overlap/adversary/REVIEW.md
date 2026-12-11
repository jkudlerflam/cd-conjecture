# overlap/adversary: review of construction/ (G(l,g), n = 2 at R = 6) and nogo/

Claude Opus 5.5 (in-team adversary) for Sal Pace, 2026-12-11. **Status: FINAL for this pass. Nothing here has had
human review.** All key checks use my own code (`adv_engine.py`, which imports nothing from construction/ or nogo/).
Tags: [proved], [numerical], [heuristic], [recalled]. Runtimes are on 1 core.

| Script | What it checks | Log | Runtime |
|---|---|---|---|
| `gcode_check.py` | G(2,2), G(3,2): full 2^14 ring space, energetics of the illegal sector, locality of legality, penalty, SU(3) nesting, Hamming weights | `gcode_check.log` | 12 s |
| `hub2_check.py` | n = 2, R = 6 example: full space, open SU(2), gauge as a matrix identity, rings, 4-object ordering, exchange scale | `hub2_check.log` | 5 s |
| `scan_pad.py` | NOGO §4 row 1 rebuilt, with extra padding E in every gap | `scan_pad.log`, `scan_pad_len4_E23.log` | 1 min (E ≤ 1), 3 min (E = 2, 3, words ≤ 4) |
| `scan_proj.py` | strong-coupling extension: 128 forbidden-pattern manifolds × 64 move graphs at R = 3 | `scan_proj*.log/json` | 1–2 min |
| `scan_control.py` | positive control: the same criteria do find W = {1, 11} for the R = 6 Hubbard-type graph | `scan_control.log` | 5 s |

## Verdicts

| # | Claim | Verdict |
|---|---|---|
| C1 | G(l,g): legal sector is invariant, labels are exactly protected, and decoding is local and unambiguous | **survives** |
| C2 | Legal sector is the low-energy sector (CONSTRUCTION caveat: "not checked") | **survives at tested sizes; caveat closable** |
| C3 | All n words are exactly degenerate, with label-blind hops and exact SU(n) | **survives for the literal H; scope-corrected (fine-tuned, PR8 window ~J)** |
| C4 | c = n for the SU(n) word t–J model | **heuristic, scope-corrected** |
| C5 | Range table, and "native beats interleaving from R = 17" | **counts survive; relevance scope-corrected** |
| E1 | n = 2, R = 6: protection; open SU(2); sign ≡ like-label exclusion; E(AAAA) > E(AAAB) > E(AABB) | **all survive**; ring SU(2) break confirmed |
| N1 | T1 for qubits: ≤ 1 label, or ≤ 2^(R−1) − 1 after blocking | **≤ 1 is correct ("≤ 2" over-counts); blocked form scope-corrected (vacuous)** |
| N2 | R = 3 exhaustive scan: no two passing protected word labels | **survives, and extends to the strong-coupling class; scope stated below** |
| N3 | JW: composites pass with sign (−1)^(kk′) using only range-3 hops | **scope-corrected: a conditional identity, not a passing result** |
| N4 | Information bound w ≤ 2m + 1 and joint storage log₂(n(n+1)/2) | **derivation survives; it does not bound n at fixed R** |
| S | Proposed overall summary | **corrected (end of file)** |

## 1. Construction G(l,g)

**C1 [numerical, own code].** I rebuilt the terms (hop `0^g 1c 0^(g+1) ↔ 0^(g+1) 1c 0^g` with amplitude −t, and the
swap `1c 0^g 1c′ → 1c′ 0^g 1c` with amplitude +J for every ordered pair, diagonal when c = c′). The full 2^14 ring
space was checked for G(2,2) (n = 2, R = 8) and G(3,2) (n = 3, R = 10). There are 0 legal↔illegal matrix elements
and 0 content changes. My decoder starts at **every** 1 that is preceded by 0^g and raises an error if two starts
give different parses. No ambiguity occurs. Sizes recounted: n(6,3) = 24 (tribonacci, length-5 strings with no
000), with hop range 14 and swap range 17. **Survives.**

**C2: is the legal sector the low-energy sector? [numerical]** H conserves N₁ (the number of 1s), and both the legal
and the illegal subspaces are invariant. At L = 14 (ring, t = 1, J = 0.5) the legal block is lower than the illegal
block in **every** N₁ sector that has legal states. The global ground state over all 2^14 states is legal: G(2,2)
E₀ = −3.471 at N₁ = 5, and G(3,2) E₀ = −3.019 at N₁ = 6. The mechanism is simple. A move fires only on an isolated
codeword with ≥ g and ≥ g+1 zeros around it, so illegal debris is frozen (zero kinetic energy) and acts as a hard
wall. Illegal states cost kinetic energy and gain nothing. The H has no negative diagonal terms.

**A penalty can make this rigorous without touching SU(n).** Legality is a local (SFT) property with window
W = 5 for G(2,2) and W = 6 for G(3,2). This is checked as an exact equivalence on all rings with L = 10–14, and it
fits W = l + g + 1, which is less than R. The penalty Δ·Σ_x [window x illegal] has range W < R and **vanishes
identically on legal configurations**. Because the legal sector is already invariant, the legal-sector Hamiltonian,
and so its SU(n) structure, is unchanged exactly. With the penalty (Δ = 2, 27 patterns) the global ground state of
G(3,2), L = 14, is still legal with the same E₀. **Survives.** The CONSTRUCTION caveat can be upgraded from "not
checked" to "checked at L = 14; a range-(l+g+1) penalty makes it robust". The general-L statement is [heuristic]:
debris is frozen, so its cost per defect is O(t).

**C3: degeneracy and label-blindness.**
* *Hop amplitude independent of the word:* yes, by construction. Every codeword has the same length l+1 and the same
  gap rule, so the squeezed model is literally content-blind [proved]. My G(3,2) ring check (L = 18, 21, 27) gives
  spec(aa) = spec(bb) to 1e-14, spec(aa) ⊂ spec(ab), and spec(aaa) ⊂ spec(aab) ⊂ spec(abc) to ≤ 9e-14, for both signs
  of J. That is exact SU(3) on rings, because the footprints are equal. For J > 0, unlike is lower:
  E₀(abc) = −5.538 < E₀(aab) = −5.463 < E₀(aaa) = −5.408 at L = 27. For J < 0 the multiplet is degenerate
  (ferromagnet). This confirms the construction's G(6,3) claims at a smaller n.
* *Word self-energies (PR8):* the literal H has **no** diagonal term except +J on like contacts, which is part of J·P.
  The self-energies are therefore exactly equal. **Scope correction:** this degeneracy is **tuned**, not protected.
  - B5: no on-site symmetry is available.
  - The codewords have different Hamming weights (G(6,3): weights 3–7 with multiplicities 1, 7, 10, 5, 1), so a
    uniform Z field already gives ε_c = −h·wt(c).
  - The generic range-R perturbation splits the n² + n pattern coefficients, which must all be equal.
  - With exactly conserved contents, PR8 applies to the perturbed model. In the word t–J model at 0 < J ≪ t the charge
    sector is content-blind (spinless fermions in squeezed coordinates). The mixing gain is therefore only the
    spin-sector energy, of order J·ρ per length, not t. So the robustness window is spread(ε_c) ≲ J·(…), and
    larger spreads depopulate species and lower c.
  - The construction does not state this, and it should.

**C4: c = n [heuristic].** Inside the legal sector, J·P = 2J S·S + J/2 for n = 2, and in general J·P equals an
antiferromagnetic SU(n) exchange plus a nearest-neighbour (in squeezed coordinates) repulsion. So the model is a t–J–V
model, not exactly t–J. The signs_r4 item 4 caveats carry over: c = n only for 0 < J ≪ t at incommensurate filling.
The SU(2) t–J chain has a spin gap at low density near J/t ≈ 2–3 and phase-separates for J/t ≳ 3.2 [recalled].
Nothing is known here for SU(24) at J/t = 0.5, which is the value the construction uses.

Filling is also not free in the literal H. It has no chemical potential, so the global ground state picks N₁
energetically. A Z field would break SU(n). A **label-blind marker chemical potential** μ·Σ[0^g 1] (range g+1, which
counts words exactly on the legal sector) tunes filling without breaking SU(n). It should be added to the literal
model.

Status: c = n is plausible for J/t small and filling tuned by the marker potential. It is not measured, and no
large-n SU(n) t–J phase diagram was checked.

**C5: range table and R = 17 [counts survive; relevance scope-corrected].**
* The counts are right. Both designs are bounded at fixed R, so R = 17 says nothing about the fixed-R
  unbounded-c question. It is a **resource-scaling** statement: c ≈ 2^(R/2) for native words against c = R − 1 for
  interleaving. That is relevant to the project's "large c at fixed d = 2" priority, since it gives an exponential c
  in R.
* "Native wins from R = 17" is specific to G(l,g). The window-lemma ceiling n ≤ 2^⌊R/2⌋ would allow a win from
  R ≈ 8. Within the class "rigid swap of whole words 1…1 at gap ≥ 1", a word of length s gives n ≤ 2^(s−2) at
  R ≥ 2s+1, so the earliest possible win in that class is R ≈ 13 [proved, counting]. The crossover is somewhere in
  R ∈ [8, 17] and is not sharp.
* **Simplicity cost** (project priority): the literal H is n² + n range-R pattern projectors, so roughly 600 terms at
  n = 24. Each is ~4^R Pauli strings, with only two independent coefficients (t, J). Interleaving at R = 17 is one hop
  term plus 15 interactions.

## 2. n = 2 example at R = 6 (A = 1, B = 11, D = 111) [numerical, own code]

* **Protection:** full 2^L open chains, L = 10 and 12, both s: H is hermitian, with 0 legal→illegal transitions and
  0 changes of (N_A + N_D, N_B + N_D). **Survives.**
* **Open-chain SU(2):** spec(AA, L) = spec(BB, L+2) exactly, and AA ⊂ AB to 9e-15 (L = 10, 13). For 3 objects,
  AAA ⊂ AAB to 1.5e-14 and AAB = ABB to 1.7e-14. **Survives.**
* **Sign ≡ exclusion:** G H(s=−1) G = H(s=+1) holds as an **exact matrix identity**, with G = (−1)^(#inversions) and D
  read as "AB". Sectors checked: AB at L = 12, AABB and ABAB at L = 16 (dimension 1215). **Survives.**
  Interpretation: on open chains the s = +1 model is stoquastic and isospectral. The unlike-below-like ordering comes
  from like-label exclusion (AA and BB have no overlap state), which is a Lieb–Mattis-type mechanism. It does not
  come from a sign. This is consistent with O1, whose label-blind-contact hypothesis fails here.
* **Rings:** SU(2) is broken. The sectors are not even the same size (AA at L = 11 has dimension 44, BB at L = 13 has
  dimension 52), with level mismatches of 0.02–0.29. It is a boundary (twist) effect, harmless for bulk c on open
  chains. **Confirmed.**
* **Ordering:** E(AAAA) > E(AAAB) > E(AABB) at U = 1, 2, 4 (for example −6.562 > −6.654 > −6.687). **Survives.**
* **Extra:** the label-exchange scale is small. E(AA) − E₀(AB) at L_AA = 14 is 0.016, 0.014, 0.011, 0.008, 0.005,
  0.003 for U = 0.5, 1, 2, 4, 8, 16. The labels are slow even at U ≲ t, consistent with the 0.004 overlap (D) weight.

## 3. nogo/

**N1: T1 on qubits.** With Σ′ = {1}, α(I) ≤ |Σ′| = 1. Directly: if (0,1) ∈ I the only invariant is N₁, so
W = {1^k} for a single k (if W contained two values, for example {1, 11}, then N₁ = 2 would not fix the content).
**≤ 1 is correct, and "≤ 2" over-counts**; it presumably counts the background letter.

Either number is **vacuous** for the questions in play:
* T1's hypothesis (unconstrained state space, adjacent transpositions of conserved letters) on qubits is just
  XX-type hopping.
* The blocked form ≤ 2^(R−1) − 1 needs moves that conserve (R−1)-qubit block letters, which one-qubit TI does not
  generically produce.
* G(l,g) and the n = 2 example are outside T1 anyway: both have constrained legal sectors, and their rigid moves
  change block letters.

So T1 should be reported as "binds only unconstrained letter-transposition dynamics", not as a qubit ceiling.

**N2: R = 3 scan.**
* *What was enumerated:* all 2^6 = 64 subsets of the 6 weight-preserving range-3 pattern pairs
  (001–010, 001–100, 010–100, 011–101, 011–110, 101–110). The words are the 12 strings that start and end in 1, have
  no 00, and have length ≤ 5. Tests are on **two objects only**, in the **tightest open box** 0²u0²v0², by
  connectivity only.
* *Own rebuild:* `scan_pad.py` reproduces {0: 15, 1: 49}.
* *Larger boxes* give the same {0: 15, 1: 49}: each gap 3 zeros with words ≤ 5, and each gap 4 or 5 zeros with
  words ≤ 4 (`scan_pad_len4_E23.log`). So passing that needs more room is not being missed. The run at gaps of 4 with
  words ≤ 5 was stopped for time.
* *Stronger than stated:* projecting onto the U → ∞ manifold of any forbidden set of 3-patterns (000 kept) gives
  first-order constrained move graphs of effective range 5, which are not among the 64. Over all 128 × 64 = 8192 of
  them (words ≤ 4 with gaps 3 or 4, and words ≤ 5 with gaps 3), **none** has two passing protected labels
  (histogram {0: 7318, 1: 874}).
* *Positive control:* the same criteria applied to the R = 6 Hubbard-type move graph return W ⊇ {1, 11}.
  `scan_control.py` also exposed a parse bug in a naive split. The nogo's own `parse` handles long gaps correctly.

Remaining scope, which should be stated in NOGO.md:
* words ≤ 5 (redundancy m ≤ 2);
* two-object configurations only;
* open boxes of bounded size;
* product-basis Krylov connectivity (no caging or interference);
* N₁-conserving moves;
* first order;
* fine-tuned cancellations between overlapping R = 3 patterns can produce 4-site contexts that are not among the 64.

"Exhaustive" is accurate only for this class.

**N3: JW sign.**
* S1 (support preservation) is standard and survives.
* S2 is a correct **kinematic identity**: the cycle sign equals the parity of the constituent permutation the cycle
  induces. But "(−1)^(kk′) for passing" assumes the passing loop moves the constituents as blocks.
* The constituents are identical. NNN hops inside one object (110 ↔ 011) transpose constituents, so different loops
  with the same endpoints carry different signs. Which sign a label-blind passing amplitude gets depends on the
  paths, and with joint encoding (I3) the constituents are not object-bound.
* S3(ii) only states the sign of a passing cycle **if one exists** with object-bound constituents. It does not show
  that range-3 hops can pass extended composites while keeping labels protected. The nogo's own R = 3 scan, and my
  projected extension, find no such passing for words ≤ 5.

**Scope-corrected:** "no range bound comes from the sign" survives; "composites pass with sign (−1)^(kk′) at R = 3"
should read "would pass, if a protected block-preserving passing path existed".

**N4: information bound.** I re-derived it.
* Distinct unordered pairs lie in orthogonal content sectors, so Σ_{a≤b} D_ab ≤ 2^|U|, which gives
  |U| ≥ log₂(n(n+1)/2). With odd parity, fixed χ fixes the parity of U, which gives log₂(n(n+1)).
* Then w = 2s − |U| ≤ 2m + 1 − log₂(1+1/n), and the average D_ab ≤ 2^(2m+1−w)·n/(n+1). All of this is correct.
* Hypotheses: a product split φ_ab ⊗ χ with χ independent of the labels, and one region U.
* It limits overlap **depth** only. Passing at shallow depth (union ≈ 2s − O(1)), or by a rigid swap (G(l,g)), is
  untouched. So I1/I2 bound **neither n nor R**. The statement "full interpenetration needs rate ≤ ½" is correct but
  optional.

## 4. Corrected overall summary

> The d = 4 no-goes do not exclude any fixed R ≥ 3. Their qubit forms bind only specific classes:
> * T1 binds unconstrained letter transpositions (≤ 1 label, so it is vacuous here).
> * The window lemma binds swaps generated at order k.
> * The R = 3 scan, which I extended to all strong-coupling projected graphs, binds N₁-conserving product-basis
>   dynamics with words ≤ 5.
> * The JW sign gives no range bound, and no protected passing of composites at R = 3 is known.
>
> At first order there are explicit, literally protected native word models G(l,g). Their legal sector is
> invariant, decodes locally, is the low-energy sector at the tested sizes, and can be made so robustly by a
> range-(l+g+1) penalty that leaves SU(n) exact. They are exactly SU(n)-symmetric t–J–V chains of n ≈ 2^(R/2) words
> at range R ≈ 2 log₂ n. This is exponentially more labels per range than interleaving (c = R − 1). G(l,g) overtakes
> interleaving at R = 17, and the window lemma would allow from R ≈ 8.
>
> c = n is heuristic. It requires 0 < J ≪ t, filling tuned by a label-blind marker potential, and **tuned** equality
> of the n² + n pattern coefficients. Nothing protects that equality (no on-site symmetry; Hamming weights differ),
> and by PR8 it must hold to within ~J.
>
> At fixed R, n is bounded. Growing n needs **either**
> * a label swap generated at order k ≥ (2⌈log₂ n⌉ − 1)/(R − 1), with J ∝ λ^k falling as a power of n (not fatal by
>   itself, per signs_r4 item 4, but the PR8 tolerance shrinks with J); **or**
> * resonant passing through protected overlap states, which needs joint codes with redundancy ≳ overlap depth/2
>   and content-conserving local moves. None is known beyond n = 2 (which needs R = 6, worse than interleaving's R = 3).
>
> No fixed-R family with growing c is built.
