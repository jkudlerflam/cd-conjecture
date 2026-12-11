**Status: WIP** (hierarchy workstream, Claude Opus 5.5 for Sal Pace, 2026-12-11). Nothing here has had human review.

# Slow labels: does a charge/label velocity hierarchy kill c at fixed n?

Tags: [proved] argument given here; [numerical] finite computation, script named; [heuristic] not controlled;
[read]/[recalled] from the literature (recalled = from memory, not re-checked against the paper).

## Verdict

1. **A velocity hierarchy by itself does not remove central charge at fixed n.** It makes energy-based
   estimators fail, but not the infrared theory. The calibrator is the literal d = 4 SU(3) t-J bond
   (`candidates/r4_hier_tJ.py`), where J/t is the label/charge velocity ratio. For every J > 0 the expected
   c = n = 3 (1 charge + 2 label) [recalled + heuristic]. Ground-state entanglement shows this **with no
   crossover length tied to t/J**: ring ED reads the same chord c from J/t = 1 down to 10⁻⁴, and the exact J → 0⁺
   open-chain state (Ogata–Shiba factorisation) reads c → n at L = 256 [numerical]. The worry "c = n only becomes
   visible beyond ξ ~ v_charge/v_label" is wrong for entanglement. It is right for Casimir-type estimators, which read
   Σ c_a v_a and are dominated by the fast sector.
2. **What a hierarchy can kill is the dimensionless coupling of the slow sector.** Velocities that are small are harmless
   only if every other term acting on the slow modes (one-body label energies, contacts, slow–slow interactions,
   slow–fast cross terms) is suppressed at least as strongly. A coupling λ that does not shrink with v_slow becomes
   strong (λ/v_slow → ∞). The t-J chain is safe because every label-dependent term arises at the same order J.
   (A label chemical potential δ ≫ J expels a species; adversary P1. A like/unlike contact Γ ≫ J turns the label
   sector into an Ising/colouring problem.) The numerical check is in §3 [numerical + heuristic]. For the d = 7/8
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

**Order of limits.** c is defined at fixed bond as L → ∞, so c(J) = n for every J > 0 at generic filling. At J = 0
the ground state is nⁿ-fold degenerate and not a CFT. The limit J → 0⁺ of the open-chain ground state exists, and
its entanglement still carries c = n. Nothing in c jumps at the scale L ~ t/J.

## 2. Numerics

### 2a. Ring ED at fixed L vs J/t (`ed_tJ.py`, `run_ed.sh`, `run_ed3.sh`, data `data/ed_tJ.jsonl`)

TABLE_ED

Calibration context (round-1 `numerics/README.md`): at L ≤ 12 the chord fit overestimates, c = 3 reads 3.5–3.7 and
c = 2 reads 2.08. What matters here is that **the reading does not move with J/t over four decades**, while the
gap E₁ − E₀ (a label excitation) is ∝ J: the low spectrum is the slow tower at every J [numerical]. Adversary P2 is
correct that on rings with J ≲ t/L² (most rows here) the label levels are split by the charge boundary twist
(~t/L²), not by J. The ground state's entanglement is still the same. The open-chain computation below has no twist.

### 2b. Exact J → 0⁺ open-chain state at large L (`factorized.py`, `run_fact.sh`, data `data/factorized.jsonl`)

TABLE_FACT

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

TABLE_CONTACT

## 4. Word labels at d = 4 (the construction question)

GOAL: words of length s carrying ~ρ^s labels, with Hubbard-type exclusion, label exchange at order k(s).

WORDS_TEXT

## 5. Answer to the d = 7/8 "velocity hierarchy" question

D78_TEXT

## Files

* `../../candidates/r4_hier_tJ.py`: literal d = 4 bond, n = 3 (and n = 2 with an energetically excluded 4th state).
* `ed_tJ.py`: ring ED in fixed label content, with momenta and entanglement. `run_ed.sh`, `run_ed3.sh`.
* `factorized.py`: exact J → 0⁺ open-chain entanglement (free fermions ⊗ DMRG of the squeezed SU(n) chain). `run_fact.sh`.
* `ed_contact.py`: squeezed label chain with contact Γ vs exchange J.
* `ff_check.py`: fitter calibration. `common.py`: helpers. `dmrg_tJ.py`: finite-J DMRG (too slow, not used for claims).
* `data/`: all outputs.
