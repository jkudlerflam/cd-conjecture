# Adversarial review: round 5 (resonant passing; c bounds for non-SU(n) label chains)

Status: FINAL (adversary agent, Claude Opus 5.5, 2026-12-11, about 2 h). Nothing here has had human review.
Both teammate READMEs are FINAL. chainbound (84d8d2e0) applied CB0–CB3, and passing (6e147af3) applied PA1–PA4. CB5 (below)
was found after chainbound went FINAL and is **not applied**: the team report must carry it.
All scripts in this folder are my own and import nothing from teammates' code (candidate files are used only as data).

## Most serious open objections (read first)

0. **Still open (unapplied, CB5):** chainbound §1 row "Σ X_j Z_{j+1}, r_× = 1, c = ½" is wrong as a CFT entry. The chain
   is one Majorana per site, and its spectrum is 2^{L/2}-fold degenerate on open chains (2^{L/2 − 1} on rings; own ED
   L = 8–12, `xz_degen.py`). That is a degenerate point (PC3), not c = ½. It agrees with audit sweep 10 item 77. It does
   not affect any conclusion, since the TFIM already gives r_× = 1, c = ½. Drop the row or mark it degenerate.
   Also open from audit item 77: §3.2 still lists the fields only as "J_L^a + J_R^a". The staggered/antisymmetric
   combinations are excluded by translation only if they carry nonzero momentum. Leave that to the audit.

1. **chainbound (FINAL 84d8d2e0) applied CB2/CB3:** the headline now says "[proved] for the second-order effective model;
   [heuristic, tuned] for literal chains at codimension ~m⁴; no symmetry help at r_× = 1". With that wording it
   **stands**. The report must keep the qualifier. The literal untuned chain is XYZ + DM at O(ε²) (own rebuild and
   their L = 6 ring agree), so it is gapped in the deep IR at an unobservable scale. The tuned point is an
   implicit-function heuristic, and only its first (two-site) step was carried out. The L = 5 splittings did not move
   (0.0025, 0.078 → 0.0017, 0.080), so the remaining breaking sits in ≥ 3-site terms (CB4). Their new conjecture
   "symmetry-protected ⇒ c < r_×" is untested beyond WZW cases. It is consistent with every row of PC2, including the
   Z₂-only d = 2 candidate (r_× = 3, c ≈ 2).
2. **PC1 correction accepted (my error):** the connected OSR of a bond on C^d is ≤ d² − 1, not (d² − 1)².
3. **passing: no positive claim, but the negative verdict is perturbative-face only (PA1, PA4).** T1–T4 are all
   statements about *first-order degenerate perturbation theory around a classical face* (exactly resonant moves on
   an exactly degenerate manifold). "Real low-energy overlap configurations" in the brief's sense include the
   non-perturbative regime where overlap costs O(t), not 0 or ∞. The d = 4 Hubbard chain at U ~ t is the template:
   point objects there pass with a fermionic sign, and nothing is degenerate. Neither T1 nor T3/T4 says anything about
   extended objects in that regime. T1 also needs (i) an unconstrained manifold and (ii) letter-conserving moves at
   *first* order. Virtual letter-changing processes at higher order give range-3 letter-conserving rewrites
   (abc ↔ cba), which leave the trace-monoid class. The verdict sentence "in the two classes where the question can be
   settled, it is settled negatively" must name these classes, and T3's "General reason [proved]" is a first-order
   resonance statement (tag [proved, first order at an exactly degenerate face]).

## Verdict key

stands / stands with correction / broken / not yet checkable.

## Standing checklist (rounds 1–4, carried over)

1. Microscopic d = 4: count every physical state; blocked/encoded d is not microscopic d.
2. Every term NN on the d = 4 chain (one 16×16 bond, translation invariant, Hermitian).
3. Family vs member: a family at fixed d is a sequence of 16×16 bonds h_n (what changes with n?).
4. Labels conserved by the literal bond (letter exchange between neighbouring objects destroys labels).
5. Demixing/binding: all label contents at the same N, finite density, several L.
6. Locking, dimerisation, umklapp.
7. Velocities: Casimir c reads Σ c v / v_min; use entanglement estimators. Small-L chord fits overestimate
   (≈ +0.5 at c = 3, L ≤ 12); near-degenerate ground states inflate ring entanglement.
8. Effective models vs literal ED at ≥ 2 small-parameter values.
9. Sign/gauge: O1's hypothesis is "all off-diagonal moves ≤ 0 in a label-blind gauge"; test on the literal bond.
10. [recalled] literature checked against exact values (Z_n clock / FZ parafermions c = 2(n−1)/(n+2);
    q-Potts c = 1/2, 4/5, 1 for q = 2, 3, 4 and first order for q > 4; SU(n)_1 c = n − 1; SU(2)_k c = 3k/(k+2)).

Toolkit: `adv5.py` (sparse NN-chain ED on C^n, entanglement profile, chord fit, connected OSR);
`selftest5.py` (TFIM r = 1: chord 0.502; XX r = 2: 1.03/1.025; Heisenberg r = 3: 1.05/1.04 at L = 12/16 PBC).

---------------------------------------------------------------------------------------------------------------------

## Pre-emptive objections

### PC1. Any bound c ≤ f(r) that needs no further hypothesis also bounds every fixed-d chain

The connected operator Schmidt rank (OSR) of a bond on C^d ⊗ C^d is at most (d² − 1)². So a theorem
"c ≤ f(r) for every translation-invariant NN chain on (C^n)^⊗L, any n" gives c ≤ f((d² − 1)²) at fixed d. That settles
"c bounded at fixed d" for all d, and it contradicts the project's own d = 7/8/9 candidate families if any of them is
right. A claim of that strength needs an argument that would survive at the level of the c–d conjecture itself. Any
chainbound proof must therefore state the extra hypothesis that keeps it from applying to microscopic chains, for
example conserved labels, exchange-only moves, or free/quadratic structure. Reporting must keep that hypothesis.

Second, the bond rank is not RG-invariant. A label chain is an effective model, and its bond OSR is the OSR of the
*effective* bond at the order considered. Second order in a rank-1 coupling V = A ⊗ B with intermediate energies
E_i + E_j gives P V R V P = Σ_ij f(E_i + E_j) (A|i⟩⟨i|A) ⊗ (B|j⟩⟨j|B), whose OSR is the rank of the matrix f(E_i + E_j). That rank is
generically the number of distinct intermediate levels, not 1. So a bound on c in terms of the effective label bond's
rank says nothing directly about the microscopic d = 4 bond's rank, and vice versa. "UV rank bounds IR c" needs an
argument that survives RG.

### PC2. Calibration of c against the connected OSR r (any proposed f must pass these)

| chain | r (connected OSR) | c | status |
|---|---|---|---|
| TFIM | 1 | 1/2 | exact |
| spin-1 Blume–Capel −SzSz + D Sz² − Γ Sx at its tricritical point | **1** | **7/10** | [recalled] + own ED: D = 0.91, Γ_c = 0.416, chord c = 0.704 (L = 12 PBC), gap ratio 2.62 vs 8/3 (`bc_tricrit.py`, `bc_tricrit.log`) |
| XX / spin-S XY phase | 2 | 1 | exact / [recalled] |
| 3-state Potts (Ω⊗Ω† + h.c.) | 2 | 4/5 | exact |
| Heisenberg / XXZ | 3 | 1 | exact |
| d = 2 project candidate (XY, YX, ZZ, field) | 3 | ≈ 2 | [numerical, conditional] (STATUS.md) |
| SU(n) Sutherland P | n² − 1 | n − 1 | exact |
| free fermions, hopping matrix of rank ρ (OSR 2ρ in JW form) | 2ρ | ≤ ρ | [proved, below] |
| free (truncated) bosons φ⊗φ per channel | 1 per channel | 1 per channel only as the truncation is lifted (d → ∞) | heuristic |

Consequences: **c ≤ r/2 is false at r = 1** (Blume–Capel tricritical, c = 7/10), and it is false at r = 3 if the d = 2
candidate is right. Free fermions do obey c ≤ r/2: det H(k) = det(M + zT + z̄T†) is a Laurent polynomial of degree ≤ ρ in z = e^{ik},
so it has ≤ 2ρ zeros on |z| = 1, and each gapless complex chiral mode needs one. That argument uses quadraticity
essentially. Multicritical points (Landau–Ginzburg φ^{2k}) with a single r = 1 Ising-type channel give c → 1 as k grows,
at the cost of growing n and tuning.

### PC3. "c ≤ f(r)" vs "growing multiplet"

A chain at a highly degenerate point (e.g. the J → 0 limit of a t-J chain, or a Γ → ∞ fragmented point) can show a large
finite-size entanglement from the multiplet. That is not c. Any counterexample *or* bound must be evaluated on a
non-degenerate critical ground state (check the ring gap × L and the low-level degeneracy).

### PP1. passing: what a resonant-passing construction has to show

(a) a literal 16×16 bond, Hermitian, translation invariant; the overlap (passing) configurations are in the
low-energy space, meaning that their energy relative to separated objects is O(hopping), not a penalty U ≫ t;
(b) labels conserved by the literal bond, including at overlap (no letter transfer between overlapping words). Check
the conserved quantity on the full sparse H, not on the effective model;
(c) the fermionic sign: the passing loop (A B → overlap → B A → … back) carries a π flux that no label-blind diagonal gauge
removes. Equivalently O1's hypothesis fails on the literal bond. Report the cycle test;
(d) family: what is h_n? If the bond is fixed and n is a word length chosen by the author, the ground state must
select those words (P1 of round 4: word self-energies within O(J) of each other);
(e) 4^ℓ ≥ n(n − 1)/2 configurations in an overlap region of ℓ sites: the passing path length grows like log₄ n. Say how
the passing amplitude scales with n (bounded order in t? then velocity ~ t^{O(log n)});
(f) c from entanglement at ≥ 2 sizes, all label contents at the same N, finite density.

---------------------------------------------------------------------------------------------------------------------

## chainbound/ (WIP, README draft at commit f5003eaa)

### CB0. §1 table and the correction to PC1

Verdict: **stands; PC1 corrected.** R(h) is d² × d², so r_× ≤ d² − 1. The consequence in PC1 (a general f bounds every
fixed-d chain, c ≤ f(d² − 1)) is unchanged. The table's ranks agree with my `osr()` for TFIM (1), XX (2), Heisenberg (3).

### CB1. §2 quadratic fermions: c ≤ r_×/2 [proved]

Verdict: **stands.** p(z) = z^{2N} det h(k)/i^{2N} = det(Mz² + Az − Mᵀ). Its degree is ≤ 2N + ρ, it vanishes to order ≥ 2N − ρ at 0,
so it has ≤ 2ρ nonzero roots. With c = N_cross/4 (each Majorana crossing double-counted by the BdG doubling), c ≤ ρ/2.
The JW realignment argument (γ̃_aP, γ̃_b distinct traceless Paulis) is right, so r_× = rank M. Matches PC2. Scope:
quadratic in the *same* fermions whose JW strings are local; it says nothing about interacting chains, as the README says.

### CB2. §3.1 rank-one second-order universality [proved] / §3.2 IR transfer [heuristic]

Verdict: **§3.1 stands; §3.2 stands with correction (see top item 1).**
* Algebra re-derived. A, B connect only L ↔ E_A, L ↔ E_B. Second order: the only return path is the same bond, so there
  are no 3-site terms. Third order: V acting on (E_A, E_B) can only return to L ⊗ L, so its Q-projection is 0. Fourth order is
  the first correction (range ≤ 4, as stated).
* Own rebuild (`r1_own.py`, `r1_own.log`; balanced Cauchy frame with my own shells D_s = 1 + 0.5·1.7^s,
  D′_t = 1.3 + 0.6·1.7^t, my own random Q). UV r_× = 1, n = 8, ‖A‖ = ‖B‖ = 14.7. The exact two-site exchange tensor
  → ½·1 (Heisenberg in Pauli normalisation) as ε → 0. The deviations are (−3830, −220, +4049)·λ² in the
  eigenvalues, stable over ε = 0.2 … 0.025, i.e. **three distinct eigenvalues, XYZ**, with DM ≈ 300λ². (The on-site field
  at second order is ≈ 50·λ² per site, far above J; c_L must cancel it, which it does by construction.)
* §3.2 says "translation forbids every primary; what remains are the marginal current–current couplings". It omits the
  uniform-field operators Σ_j T^a_j → J_L^a + J_R^a (dimension 1, translation invariant, generated at O(λ⁴) on-site
  and by 3-site terms). For m = 2 a field transverse to the anisotropy axis gaps. Tunable via c_L, but it must be counted.
* m = 2 counting: the c = 1 set within {symmetric anisotropy (5), DM (3), field (3)} is "uniaxial, easy-plane, with DM
  and field along the axis", codimension ≈ 2 + 2 + 2 = 6. The literal chain as built is off it at O(ε²).

### CB3. Lemma (new, adversary) [proved]: symmetries of r_× = 1 chains are local up to Z₂

Let h = A⊗B + (one-site) with A, B traceless Hermitian, and let u be an on-site unitary with (u⊗u)h(u⊗u)† = h and
u(one-site)u† = (one-site). Then uAu† ⊗ uBu† = A ⊗ B, so uAu† = αA and uBu† = B/α. Unitary conjugation preserves the
spectrum of the Hermitian A, so α ∈ ℝ and |α| = 1. Hence χ(u) := α = ±1 is a character. If χ(u) = 1, then [u_j, H] = 0 for u applied on any
single site j, a local symmetry. Every element of the identity component has χ = 1. Consequences: (i) an r_× = 1 chain has no
continuous global symmetry that is not a product of local ones; (ii) in the §3.1 construction with the swap target, the
second-order bond Σ C X_s ⊗ Y_t must commute with u ⊗ 1 for χ(u) = 1, so u acts on L as a scalar. The label-space
symmetry is at most Z₂ (with antiunitaries likewise). Compare: the TFIM and Blume–Capel examples (c = ½, 7/10) are
exactly Z₂-protected/tuned criticality. This is the structural reason the r_× = 1 route needs codimension ~(m² − 1)².
Suggested addition to chainbound: "open: c ≤ f(r_×) for chains whose criticality is protected by symmetry (or is
generic)"; at r_× = 1 the lemma leaves only Z₂.

---------------------------------------------------------------------------------------------------------------------

## passing/ (WIP, README draft)

### PA1. Verdict sentence and T1 scope

Claim: "In the two classes where the question can be settled, it is settled negatively", with T1 "if the low-energy
manifold contains all words and the moves are adjacent transpositions …".
Verdict: **stands with correction (scope).** On a NN chain a letter-conserving two-site move *is* a transposition
xy ↔ yx, so the move class is general for letter-conserving dynamics. The hypothesis "the low-energy manifold contains all
words" is not: hard energetic constraints (forbidden contacts at U = ∞) restrict the manifold, and constrained
transposition dynamics has non-trace-monoid invariants. Round 4's Γ = ∞ unlike-contact chain is an example: its
invariant is a Z₃∗Z₃ word, which is not a trace (HI3). T4 covers energetic constraints only in the two-lane, diagonal-energy class with
values {−1, 0, 1, ∞}. The verdict must carry "letter-conserving moves on an unconstrained manifold (T1) or two-lane
diagonal-energy models (T4)". The membership-problem paragraph ((a)–(c)) is a heuristic generalisation; tag it.
(Free-product invariants are non-commutative, so constrained models likely freeze order too, but that is not proved.)

### PA2. T2 caps + messengers: labels conserved exactly, order frozen

Verdict: **stands.** Own rebuild from the docstring equals `candidates/r5_pass_capmsg.py` bond() exactly (two
parameter sets incl. s = −1). Configuration-graph BFS (`capmsg_own.py`, `capmsg_own.log`), open and ring chains
L = 9–11, 240 random components with 1–3 objects: the body-count sequence (cyclic on rings, pairing fixed by
"no 0 inside, no X/D outside") is constant on every component; 0 violations. It is a control (frozen order, c from labels
= 0), and is reported as one.

### PA3. T3/T4/T5

T3 numbers (first-order move graph; ED error ∝ t²) are consistent with the logs; not independently rerun yet. T5 is
[heuristic + recalled]: SU(n) Hubbard/t-J at incommensurate filling has c = n (1 charge + (n − 1) SU(n)₁) [recalled,
consistent with round 4 hierarchy]; "up to 2n with two open lanes" is speculation, tag it.

### PA4. T1 proof check, and T3 "general reason"

* T1 proof: **stands** in its class. Commuting words in {x, y}* are powers of a common primitive word, so the invariant
  is the additive vector Σ e(w_i). An integer relation among the e(w) gives two different multisets with the same
  invariant, and by the projection lemma they lie in the same trace class = the same move-graph component. So
  protection ⇔ linear independence, and |W| ≤ D ≤ 6. The α(I) ≤ 3 refinement uses Duboc [recalled] and is checked
  exhaustively to length 5. Fine. Class limits: see top item 3 (first-order, letter-conserving, unconstrained manifold).
  The "caging" loophole is correctly flagged.
* T3 "if (0,0) is inert, an object advances only by (end, empty) moves; the same pattern is resonant next to another
  object unless a contact energy blocks it; blocking contacts also prevent touching at first order": correct as a
  first-order statement at an exactly degenerate face. It does not cover objects whose contacts cost O(t), where
  touching is virtual-but-cheap and passing proceeds through a band of overlap states (the Hubbard-type regime).
  Tag accordingly.

### CB4. chainbound FINAL: re-check of the applied corrections

* Headline and table items 4/4′: **stand as reworded.** Tuning count: K ((m² − 1)² parameters, arbitrary at second order)
  plus c_L (m² − 1) against (m² − 1)² marginal couplings plus m² − 1 fields. The leading-order map is the identity, so an
  implicit-function argument is reasonable [heuristic]. Only the two-site step was done (`log_tune_eps0.3.txt`: exact
  two-site tensor isotropic to 2·10⁻¹⁰). The ring splittings barely change, so the codimension count, not the
  two-site fit, is what has to work. Chiral J_L J_L and scalar-chirality terms do not gap (purely chiral or
  velocity-type), as stated.
* CB3 as adopted: correct. A remark on my own statement: the hypothesis "u(one-site)u† = one-site" is not needed.
  Conjugation by u⊗u preserves the Hilbert–Schmidt-orthogonal split (traceless⊗traceless) ⊕ (one-site + constants),
  so invariance of h up to telescoping terms already gives invariance of its connected part A⊗B. (In infinite
  dimension, e.g. a free boson with shift symmetry and bond φ⊗φ, the split fails. That is why a noncompact boson has a
  continuous symmetry at "rank 1". It is irrelevant at finite d.)
* New conjecture "symmetry-protected ⇒ c < r_×" (§3.2, tagged conjecture): fine as a conjecture. Note that at r_× = 1 it
  is vacuous: Z₂ alone cannot protect gaplessness (no LSM anomaly with a single Z₂), so every r_× = 1 critical point is
  tuned. The first non-trivial test is r_× = 2 with a U(1) (A of charge 1, bond A⊗A† + h.c.) at incommensurate filling,
  where c ≥ 2 would break it. I found no such example. Its rank bound "G irreducible, adjoint channel ⇒ r_× ≥ dim 𝔤" needs
  "coupled through some nontrivial G-channel ρ ⊂ End(C^n)", which gives r_× ≥ dim ρ. Minor.

### CB5. §1 row "Σ X_j Z_{j+1}" (found after FINAL; unapplied)

Verdict: **broken as a c entry.** X_jZ_{j+1} anticommutes with its neighbours and commutes otherwise, so H = Σ iγ_jγ_{j+1}
with one Majorana per site. Half the degrees of freedom are free. Own ED (`xz_degen.py`, `xz_degen.log`): ground degeneracy
16, 32, 64 at L = 8, 10, 12 open (= 2^{L/2}) and 8, 16, 32 on rings. This is a degenerate point, not a unitary CFT with
c = ½. Harmless for the conclusions (TFIM covers r_× = 1, c = ½).

### Final verdict summary

* chainbound: §2 (free fermions c ≤ r_×/2) **stands [proved]**. §3.1 rank-one second-order universality **stands
  [proved]** (independent rebuild). The "no OSR bound" headline **stands as reworded**: proved for effective models,
  [heuristic, tuned, codimension ~m⁴] for literal chains, with no symmetry help at r_× = 1 (CB3, proved). Open:
  c ≤ f(r_×) for symmetry-protected or generic criticality (first test: r_× = 2 with U(1)). CB5 is unapplied.
* passing: negative, and **stands as scoped**: first order around an exactly degenerate classical face. T1 [proved] holds for
  letter-conserving moves on an unconstrained manifold. T2 caps + messengers is exact (own Krylov check) with frozen order. T3/T4
  hold in the two-lane diagonal-energy class (numerics not independently rerun). The non-perturbative (Hubbard-type,
  overlap cost O(t)) regime and constrained manifolds are not covered.
* No growing-c d = 4 NN family was produced in round 5.
