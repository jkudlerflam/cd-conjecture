**Status: FINAL** (hierarchy workstream, Claude Opus 5.5 for Sal Pace, 2026-12-11). Nothing here has had human review.
Adversary items P1 and P2 ([../adversary/ATTACK.md](../adversary/ATTACK.md)) are answered in §2a and §4.

# Slow labels: does a charge/label velocity hierarchy kill c at fixed n?

Tags: [proved] argument given here; [numerical] finite computation, script named; [heuristic] not controlled;
[read]/[recalled] from the literature (recalled = from memory, not re-checked against the paper).

## Corrections from adversarial review (applied by the team lead; [../adversary/ATTACK.md](../adversary/ATTACK.md) HI3, HI5)

This folder went FINAL before these were posted; they override the text below.
* **HI3 [broken].** §3's "unlike-favouring contacts Γ ≫ J only lower the label velocity ~2×" does not hold. The Γ = 100J
  data sit at the Γ = ∞ limit, which is exactly fragmented (only move +++ ↔ −−− on steps; a Z₃∗Z₃ word is conserved
  on every Krylov component). Adversary ED to L = 24: chord c falls 2.13 → 1.91, mid-chain slope gives c ≈ 1.7, and
  L·gap drifts down (gap ∝ L^−1.26), against a flat L·gap at Γ = 0. The infrared is unresolved; the sentence "the
  danger list is specific" is withdrawn.
* **HI5.** W1 is correct, but what it proves is "at most a bounded number of degenerate words per end class".

## Verdict

1. **A velocity hierarchy by itself does not remove central charge at fixed n.** It makes energy-based
   estimators fail, but not the infrared theory. The calibrator is the literal d = 4 SU(3) t-J bond
   (`candidates/r4_hier_tJ.py`), where J/t is the label/charge velocity ratio. For 0 < J ≪ t the expected
   c = n = 3 (1 charge + 2 label) [recalled + heuristic] (not for every J > 0: spin-gap and phase-separated regions exist at J ~ t, audit sweep 10). Ground-state entanglement shows this **with no
   crossover length tied to t/J**: ring ED reads the same chord c from J/t = 1 down to 10⁻⁴, and the exact J → 0⁺
   open-chain state (Ogata–Shiba factorisation) reads c → n at L = 256 [numerical]. The worry "c = n only becomes
   visible beyond ξ ~ v_charge/v_label" is wrong for entanglement. It is right for Casimir-type estimators, which read
   Σ c_a v_a and are dominated by the fast sector.
2. **What a hierarchy can kill is the dimensionless coupling of the slow sector.** Velocities that are small are harmless
   only if every other term acting on the slow modes (one-body label energies, contacts, slow–slow interactions,
   slow–fast cross terms) is suppressed at least as strongly. A coupling λ that does not shrink with v_slow becomes
   strong (λ/v_slow → ∞). The t-J chain is safe because every label-dependent term arises at the same order J.
   Three failure modes are checked in §3 [numerical + heuristic]: a label chemical-potential spread δ ≫ J expels
   species (adversary P1); like-favouring contacts Γ ≲ −2J demix; and n = 2 locks at commensurate content. Unlike-
   favouring contacts Γ = 100 J at n = 3 do not kill c at L ≤ 15. For the d = 7/8
   families the question to ask is therefore not "are the velocities small?" but "do the residual couplings among
   the slow modes scale like the slow velocities?". Their one-loop strong-coupling flow is the second failure, not
   the first.
3. **The velocity-weighted bound is consistent with slow labels.** Σ c_a v_a ≤ π M log₂ d allows n labels if
   v_label ≲ 1/n. Words of length s ~ log₄ n with exchange at order k(s) ≥ s give v_label ~ ε^{k(s)} ≤ n^{−log₄(1/ε)},
   a power of n with exponent > 1 once ε < 1/4. Even SU(n) Sutherland at fixed J has v = 2πJ/n. No tension [proved:
   arithmetic].
4. **The literal d = 4 word route fails before the hierarchy matters [heuristic, with a counting argument, §4].**
   At NN, the only way to permute words is letter by letter. Every intermediate configuration either is another pair
   of legal words (content transfer between neighbours, a label-changing process at low order) or must be gapped by a
   code constraint that NN terms can check only on 2-letter windows. So the leading label-changing process is content
   transfer, not exchange, and the label sector is the letter-level theory (bounded c at d = 4). I found no
   d = 4 bond in which whole-word exchange is the leading label process, so there is **no literal growing-n member**.
   The literal bond provided is the point-object case n = 3 (the d = 4 ceiling) with a tunable hierarchy.

## 1. The literal bond and its effective model

`candidates/r4_hier_tJ.py`, `bond(n=3, J, t=1, mu=0)`: site states 0 = hole, 1..3 = object with label a.
h = −t Σ_a(|0a⟩⟨a0| + h.c.) + J Σ_{a,b≥1}(|ba⟩⟨ab| − |ab⟩⟨ab|) − (μ/2)(n_x + n_{x+1}). This is the U = ∞ SU(3)
Hubbard chain plus its superexchange J(P − 1) ≈ (2t²/U)(P − 1) on occupied neighbours. Like labels cannot share a site
(Pauli), so they gain no virtual-hopping energy. This is the Hubbard-type exclusion evasion (OB1), compressed to point
objects. Hierarchy: v_charge = 2t sin(πρ), v_label ≈ ρ·(2π/n)·J_eff, J_eff = J(ρ² − sin²(πρ)/π²)/ρ
(free-fermion nearest-neighbour probability). At ρ = 3/4, v_label ≈ 1.07 J and v_charge ≈ 1.41 t [heuristic,
Ogata–Shiba].

**J → 0⁺ structure [proved for open chains].** At J = 0 hard-core NN hopping never passes objects, so the squeezed
label sequence σ is conserved. On an open chain, the hopping spectrum is independent of σ: the ground space is
Φ_FF ⊗ (ℂⁿ)^{⊗N}, with Φ_FF the free spinless-fermion ground state. First-order degenerate perturbation theory in J
gives P H_J P = Σ_i J_i (P_{i,i+1} − 1) on the squeezed chain, with J_i = J·Prob_Φ(objects i, i+1 adjacent) > 0: an
SU(n) Heisenberg chain. So for J below the finite-size charge gap (~t/L) the ground state is Φ_FF ⊗ χ_SU(n) + O(JL/t),
with a unique χ for N divisible by n (Lieb–Mattis/Sutherland). Its block entropy is exactly
S(ℓ) = S_FF(ℓ) + Σ_m p_m(ℓ) S_spin(m): Schmidt blocks are labelled by the particle number m in the block, p_m is its
distribution and S_spin(m) is the squeezed-chain entropy of the first m labels.

**Fixed J, L → ∞ [recalled + heuristic].** For L ≫ t/J the perturbative statement fails, but bosonisation takes over. The
SU(n) Hubbard / t-J chain at incommensurate filling is a metal with one charge mode and an SU(n)₁ label sector,
c = n, for repulsive U including the t-J regime. Umklapp gaps open only at commensurate fillings: the Mott state at
one object per site, ρ = 1, which is excluded here, and higher-order umklapp at ρ = p/q, which is irrelevant for the
free-fermion-like charge sector at small J (Assaraf, Azaria, Caffarel, Lecheminant PRB 60, 2299 (1999);
Capponi, Lecheminant, Totsuka, Ann. Phys. 367, 50 (2016); Sutherland PRB 12, 3795 (1975); Ogata–Shiba PRB 41, 2326
(1990)) [recalled]. Spin–charge separation holds at the quadratic level by SU(n): no ∂φ_c ∂φ_s term is allowed. The
leading slow–fast couplings are irrelevant, dimension ≥ 3. The SU(n)₁ current–current term has the marginally
irrelevant sign (it is the Heisenberg sign), and its coefficient is ∝ J, so it is O(1) relative to v_label. The
relevant SU(n)₁ primaries carry momentum 2k_F and are forbidden at incommensurate filling. Corrections of order
J²/t (squeezed J₂, three-site terms) are a relative O(J/t) perturbation of the SU(n) chain, far below the
dimerisation threshold [heuristic].

**Order of limits.** c is defined at fixed bond as L → ∞, so c(J) = n for 0 < J ≪ t at generic filling (regions with J ~ t can be spin-gapped or phase separated). At J = 0
the ground state is n^N-fold degenerate (open chain) and not a CFT. The limit J → 0⁺ of the open-chain ground state exists, and
its entanglement still carries c = n. Nothing in c jumps at the scale L ~ t/J.

## 2. Numerics

### 2a. Ring ED at fixed L vs J/t (`ed_tJ.py`, `run_ed.sh`, `run_ed3.sh`, data `data/ed_tJ.jsonl`)

| n | L, content | J/t = 1 | 0.3 | 0.1 | 0.03 | 0.01 | 10⁻³ | 10⁻⁴ | (E₁−E₀)/J at J ≤ 10⁻² |
|---|---|---|---|---|---|---|---|---|---|
| 2 | 12, (3,3) | 2.28 | 2.32 | 2.37 | 2.39 | 2.40 | 2.405 | 2.405 | 1.35 (constant) |
| 2 | 14, (4,4) | (deg. GS) | 2.71 | 2.72 | 2.73 | 2.74 | 2.74 | 2.74 | 0.34 |
| 3 | 10, (3,3,3) | 3.45 | 3.46 | 3.49 | 3.50 | 3.50 | 3.50 | 3.50 | 2.1 |
| 3 | 11, (3,3,3) | 3.63 | 3.59 | 3.62 | 3.64 | 3.65 | 3.65 | 3.65 | 1.7 |
| 3 | 12, (3,3,3) | 3.60 | – | 3.59 | – | 3.62 | 3.62 | – | 1.6 |

Entries are the ring chord-fit c (ℓ ≥ 2) of the ground state. (4,4) at L = 12 is affected by a ground-state
degeneracy at J = 1 and a level crossing, so it is omitted. N even uses the fermionic boundary sign.

Calibration context (round-1 `numerics/README.md`): at L ≤ 12 the chord fit overestimates, c = 3 reads 3.5–3.7 and
c = 2 reads 2.08. What matters here is that **the reading does not move with J/t over four decades**, while the
gap E₁ − E₀ (a label excitation) is ∝ J: the low spectrum is the slow tower at every J [numerical]. Adversary P2 is
correct that on rings with J ≲ t/L² (most rows here) the label levels are split by the charge boundary twist
(~t/L²), not by J. Response: the ground state's entanglement reading does not change across the boundary
J ~ t/L² (L = 12: J ~ 7·10⁻³), and the open-chain computation below has no twist. P2's remark that c(J → 0, fixed L)
is meaningless on open chains holds only at J = 0 exactly. For any J > 0 below the charge gap the open ground state is
unique (up to SU(n) multiplets) and equals the factorised state of §1.

### 2b. Exact J → 0⁺ open-chain state at large L (`factorized.py`, `run_fact.sh`, data `data/factorized.jsonl`)

| n | L | N (ρ) | χ (squeezed chain) | c_total | charge part | squeezed SU(n) part (exact n − 1) |
|---|---|---|---|---|---|---|
| 2 | 64 | 32 (1/2) | 64 | 1.80 | 0.97 | 0.85 |
| 2 | 128 | 64 | 96 | 1.86 | 0.98 | 0.88 |
| 2 | 256 | 128 | 128 | 1.90 | 0.99 | 0.91 |
| 3 | 48 | 36 (3/4) | 128 | 2.58 | 0.97 | 1.66 |
| 3 | 96 | 72 | 192 | 2.66 | 0.98 | 1.71 |
(n = 3, L = 192, χ = 256 was stopped at the time budget; `run_fact.sh` regenerates it.)

c_total from the OBC chord fit (`common.obc_c`, smoothed over 4 bonds, |l − edge| ≥ L/8). The same fitter reads
0.963–0.977 on exact free-fermion chains, L = 48–96 (`ff_check.py`), so the readings are biased about 3% low. The
squeezed SU(n) parts approach n − 1 slowly because of the known marginal log corrections (SU(2): 0.85 → 0.91;
SU(3): 1.66 → 1.71). The trend in c_total is upward toward n at J → 0⁺, the most extreme hierarchy possible
(v_label/v_charge → 0) [numerical].

### 2c. Estimators under a hierarchy (summary)

* Entanglement (ring chord, OBC, FES in principle): velocity-free. Under a hierarchy the cost is only that DMRG must
  resolve gaps ∝ J/L, and an energy-optimising truncation starves the slow sector at finite χ. The direct finite-J
  TeNPy runs (`dmrg_tJ.py`) were too slow within the budget and are not reported.
* Casimir: E₀ = e L − π(v_c + (n − 1)v_s)/(6L). Divided by v_s it reads ≈ v_c/v_s → ∞. Divided by v_c it reads ≈ 1.
  To isolate the label part, the 1/L coefficient must be known to relative accuracy (n − 1)v_s/v_c, against charge
  corrections of relative size O(L⁻²) and twist/shell effects. That needs L ≳ (v_c/v_s)^{1/2}, before marginal logs
  [heuristic].
* Thermal: s/T = (π/3)Σ_a c_a/v_a is *dominated* by the slow sector, but only for T ≪ J.

## 3. When the hierarchy does kill c: slow-sector couplings that are not slow (`ed_contact.py`, `data/contact.jsonl`)

Squeezed label chain (the label sector alone), H = Σ_i [J(P_{i,i+1} − 1) + Γ δ(σ_i, σ_{i+1})], J = 1, rings, fixed
content. Γ is a like/unlike contact that could arise at a lower perturbative order than the exchange.

| n, L, content | Γ/J | chord c | L·(E₁ − E₀) | reading |
|---|---|---|---|---|
| 3, 12, (4,4,4) | 0 / 1 / 3 / 10 / 100 | 2.24 / 2.21 / 2.14 / 2.08 / 2.12 | 8.4 / 7.2 / 6.2 / 5.4 / 4.9 | label liquid survives unlike-favoured contacts |
| 3, 15, (5,5,5) | 0 / 10 / 100 | 2.20 / 2.02 / 2.04 | 8.4 / 5.1 / 4.7 | same |
| 3, 12, (4,4,4) | −1 / −2 / −3 / −10 | 2.24 / 2.97 / 6.5 / 5.6 | 9.0 / 3.2 / 0 / 0 | like-favoured: demixing. The huge "c" is the degenerate phase-separated/Dicke multiplet (O1 caution), not a CFT |
| 2, 12, (6,6) | 0 / 1 / 10 | 1.05 / 0.88 / 0.03 | 8.5 / 3.0 / 0.002 | equal content: Ising Néel locking (XXZ, Δ = 1 + Γ/J), gapped |
| 2, 14, (9,5) | 0 / 10 | 1.07 / 1.18 | 10.7 / 8.5 | incommensurate content: c = 1 survives |

[numerical, L ≤ 15] The label c is killed by a strong slow-sector coupling when that coupling is:
(i) like-favouring (Γ ≲ −2J): demixing, as O1/O3 predict;
(ii) a label chemical-potential spread δ ≫ J, which expels species (adversary P1: δ_c ≈ J);
(iii) commensurate locking (n = 2 at equal content).
Unlike-favoured contacts Γ ≫ J at n = 3 do **not** kill it at these sizes; they only lower the label velocity by
about 2×. (The constrained 3-colouring dynamics stays liquid.) So the danger list is specific, not "any Γ ≫ J".

## 4. Word labels at d = 4 (the construction question)

**W0. Point objects.** At d = 4 a point object carries at most 3 labels (0 = hole). The literal bond is then the SU(3)
t-J chain above (n = 3, c = 3), the ceiling, with the hierarchy J/t free. Growing n needs extended objects.

**W1 [proved]. Classical faces cannot single out a code.** Suppose the zeroth-order (diagonal, NN) energy fixes which
words are low-energy. The energy of a word with fixed end letters is then a linear function of its 2-letter-window
counts. Adversary P1 requires the n label words to be degenerate to within J. Then every word whose window-count
vector lies in the affine hull of the code's vectors (same end letters) is degenerate too. For binary letters with
fixed ends the window data of length-s words span an affine space of dimension 2, so three affinely independent
codewords make all 2^{s−2} words with those ends degenerate. Example: E(aaabbb) = ⅓E(aaaaab) + ⅔E(aabbbb). So the
low-energy manifold is all letter strings, not a code. Labels can be protected from first-order letter moves only by
higher-order splittings or by symmetry.

**W2 [numerical, combinatorial; `word_codes.py`, `word_codes_more.py`, `data/word_codes.txt`].** Suppose a code is
protected somehow, letters are conserved, and the dynamics is NN. Then ab → a′b′ needs at least d_K(ab, a′b′)
adjacent transpositions (Kendall distance). Exchange is the lowest-order label process for every pair only if
d_K(ab, ba) < d_K(ab, a′b′) for all other code pairs of equal content ("exchange-dominant" code). Largest such codes:

| letters r | s = 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|
| 2 (exhaustive to s = 6) | 2 | 2 | 3 | 3 | 3 | 4 | ≥ 4 (greedy) |
| 3 (exhaustive to s = 3) | 3 | 4 | 6 | ≥ 6 (greedy) | | | |

Growth is slow, at most about linear in s rather than ρ^s. The codes found (e.g. {aaaaaa, aaaaab, aabbbb, bbbbbb})
are not NN-checkable (W1). For the sorted binary code {0^k 1^{s−k}}, content transfer (k, m) → (k+1, m−1) costs
≤ 2s − 1 transpositions, and exchange costs (m − k)s [proved]. Transfer wins for every pair with |m − k| ≥ 2.

**W3 [heuristic]. Consequence.** With word labels at d = 4, the leading label-changing processes are letter moves and
content transfer between neighbouring words, not whole-word exchange. Labels are then not conserved per object, and
the label sector is the letter-level theory, whose c is bounded at fixed d (≤ 3 in every d = 4 example so far).
A literal family would need an exact non-on-site conservation law (Hilbert-space-fragmentation type) that freezes
word contents but lets whole words pass. At NN this requires the overlap of two passing words to store both
letters plus a membership marker, which needs more than 4 states per site. I did not build such a bond. Suppose
exchange did dominate with residual transfer terms g ≪ J_label. Those terms are anisotropic current–current
perturbations of SU(n)₁ (marginal). Then c survives or dies by the sign of a one-loop flow, with a locking length
~ exp(O(J_label/g)) [heuristic].

**Hierarchy budget if it worked.** Exchange at order k(s) ≥ d_K ≥ s with s ≥ log₄ n gives
J_label ~ ε^{k(s)} ≤ n^{−log₄(1/ε)}. Adversary P1 then demands that all n word self-energies agree to o(J_label),
through order k(s). That is a symmetry requirement: an exact symmetry whose orbit on words has size ≥ n. At d = 4
the on-site symmetry groups are too small (round 3: ≤ 2·3³¹ components, rank ≤ 3), so the orbit must come from a
non-on-site or emergent symmetry. That is the open point.

## 5. Answer to the d = 7/8 "velocity hierarchy" question

**The hierarchy is an estimation problem, not an obstruction, provided the slow sector is homogeneous.** At fixed n,
c is an infrared property. Small velocities change neither the fixed point nor the ground-state entanglement (§1, §2).
They do change which finite-size estimators work: Casimir/energy estimators read Σ c_a v_a and are blind to slow
sectors; entanglement is velocity-free. In entanglement there is no crossover length ξ ~ v_fast/v_slow; c = n is
visible from a few interparticle spacings for 0 < J/t ≪ 1, including J → 0⁺ (not at every J/t: spin-gapped and
phase-separated regions exist at J ~ t, audit items 76). The real obstruction is different: any
coupling λ acting on slow modes that is not suppressed like v_slow. Dimensionless strengths λ/v_slow then grow along
the family, and relevant terms lock on length ~ (v_slow/λ)^{1/(2−Δ)}, which shrinks as v_slow → 0. Marginal terms
flow to strong coupling after ~ exp(O(v_slow/λ)). Slow–fast quadratic couplings g must satisfy g² < v_fast·v_slow
(positivity of the Luttinger matrix) [heuristic, standard bosonisation].

For the d = 7/8 families this gives a concrete test. List every term acting on the slow modes: one-body detunings,
forward and pair-transfer amplitudes, cross-couplings to fast modes. Then check that each is O(v_slow), or
O((v_fast v_slow)^{1/2}) for slow–fast couplings. Their one-loop pair-transfer flow to strong coupling is exactly this
failure mode. It is not cured or worsened by measuring at larger L. It is decided by coupling ratios.

**Uniformity in n (what the compactness argument needs).** The velocity-weighted bound and COMPACTNESS.md need
vanishing velocities for an unbounded family. Slow labels give that, consistently. Separately, subadditivity forces the
entanglement window ℓ* ≥ c/(3 log₂ d) = n/6 sites at d = 4 before c ~ n can be read, whatever the velocities [proved,
COMPACTNESS.md inequality].

## Files

* `../../candidates/r4_hier_tJ.py`: literal d = 4 bond, n = 3 (and n = 2 with an energetically excluded 4th state).
* `ed_tJ.py`: ring ED in fixed label content, with momenta and entanglement. `run_ed.sh`, `run_ed3.sh`.
* `factorized.py`: exact J → 0⁺ open-chain entanglement (free fermions ⊗ DMRG of the squeezed SU(n) chain). `run_fact.sh`.
* `ed_contact.py`: squeezed label chain with contact Γ vs exchange J.
* `word_codes.py`, `word_codes_more.py`: exchange-dominant code search (W2).
* `ff_check.py`: fitter calibration. `common.py`: helpers. `dmrg_tJ.py`: finite-J DMRG (too slow, not used for claims).
* `data/`: all outputs.
