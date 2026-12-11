# toy_calibration: does the one-loop "switch-off at ℓ_q = ln(Λ/q)" criterion predict the real gapped/gapless boundary?

2026-12-11. Sal Pace (salpace), with Claude Opus 5.5 (agent "toy" of the d8_chiral_stability team) doing the
computation and the write-up. **Status: WIP, not audited, no human review.** Tags follow CONTRIBUTING.md:
[exact] means exact given stated inputs, [numerical] means finite-χ iDMRG or floating point, [heuristic RG] means the
one-loop patch RG of `../../d8_fragility_20261211/rg/fragility.py`, used unchanged. [mean field] means Hartree–Fock.

## Toy model (explicit)

Spinless fermions on a chain, one orbital per site, filling ν = 1/4:

    H = Σ_x [ −t1 (c†_{x+1} c_x + h.c.) + τ (e^{−iφ} c†_x c_{x+2} + h.c.) + V n_x n_{x+1} ],   t1 = τ = 1.

* Band: ε(k) = −2 cos k + 2 cos(2k − φ). This is a double well with minima near ±1.32. At ν = 1/4 there are two
  pockets and four Fermi points k0 < k1 < k2 < k3 (L R L R), with |v| ≈ 2.3 and 2.9 (unequal).
* φ = 0 is reciprocal (ε(k) = ε(−k)). In that case the Cooper pair transfer (0,3) ↔ (1,2), written
  ψ†_{L0}ψ†_{R3}ψ_{L2}ψ_{R1}, is exactly resonant. This is the same structure as in the d = 8 real members.
* For φ ≠ 0, a gauge shift cannot remove φ, because the invariant is the relative phase of the first and second
  harmonics. The pair-sum mismatch is q = |k0 + k3 − k1 − k2| ≈ 1.36 φ [exact, `band.py`]:

  | φ | 0.05 | 0.1 | 0.125 | 0.15 | 0.175 | 0.2 | 0.25 | 0.3 | 0.45 |
  |---|---|---|---|---|---|---|---|---|---|
  | q | 0.068 | 0.136 | 0.170 | 0.203 | 0.237 | 0.271 | 0.339 | 0.406 | 0.607 |

* Other non-forward quartics have mismatch ≥ 0.785 (the pocket width), which is above Λ, so they never act.
  Charge-neutral 6- to 16-fermion processes (`higher_order.py`) are listed below.
* Fragility conventions: Λ is the patch cutoff. Its default is half the smallest Fermi separation, Λ ≈ 0.39 → 0.30
  over this φ range. I also ran Λ = 0.1, the value used for the d = 8 members. "Strong" means a dimensionless vertex
  reaches 1.

## Claims

| # | claim | tag |
|---|---|---|
| 1 | At q = 0 and V < 0, the Cooper channel locks: the single-particle correlation length ξ₁ saturates while ξ_χ grows. The FES central charge falls from 2 to 1: c_fes = 1.08 (V=−1.5), 1.04 (V=−2), 1.14 (V=−1.25), against 2.0 at V = 0. ξ₁(∞) ≈ 13, 23, 35 and ≳ 60 at V = −2, −1.5, −1.25 and −1.0. V = −0.75 is unresolved at χ ≤ 96 (ξ₁ ≳ 150). | [numerical] |
| 2 | Compared with one loop at q = 0: one loop predicts runaway for both signs, with ξ₀^{1L} = e^{ℓ*}/Λ = 6.3, 10, 16 and 25 at V = −2, −1.5, −1.2 and −1.0. The measured ξ₁ ≈ 2.2 ξ₀^{1L}, a stable ratio, so one loop over-estimates the q = 0 gap by about 2× in length. | [numerical] vs [heuristic RG] |
| 3 | Repulsive sign at q = 0: V = +3 locks (c_fes ≈ 1.2 for χ ≥ 48, ξ₁ ≈ 22). At V = +2 the locked branch has lower energy than the unlocked one at equal χ = 96 (ΔE = −3.6e-5), with ξ₁ ≈ 43. One loop puts both signs in runaway, but for V > 0 it predicts ξ₀^{1L} = 77 (V=3) and 560 (V=2). Locking is stronger than one loop predicts, by ~10× in ξ at V = +2. This is provisional, since the V > 0 branches were not χ-extrapolated. | [numerical] |
| 4 | For q > 0 (V < 0), the gapped phase is a commensurate plateau. Below q_c the ground state barely depends on φ: at V = −1.5 and χ = 96, ξ₁ = 17.84, 17.86, 17.87, 17.9 for q = 0, 0.068, 0.136, 0.271, and E − E(q=0) ∝ φ² (+3.4e-5, +1.35e-4). Above q_c a c = 2 branch with ξ₁ ∝ ξ_χ takes over. This is the commensurate–incommensurate (Pokrovsky–Talapov-type) locking of the Cooper phase. | [numerical] |
| 5 | **Numerical boundary q_c(V)** from comparing the χ→∞ energies of the locked and unlocked branches, each seeded both ways (`branch.py`, `compare.py`): q_c(−1.25) ∈ (0.20, 0.27); q_c(−1.5) ≈ 0.27, where the branches are degenerate to 3e-6 with locked at 0.136 and unlocked at 0.339; q_c(−1.75) ∈ (0.34, 0.41); q_c(−2.0) ∈ (0.41, 0.50). V = −1.0 is unresolved because ξ₁ ≳ ξ_χ already at q = 0; it is unlocked at q ≥ 0.17. Inverting gives the critical coupling at fixed q: V_c ≈ −1.25 at q = 0.20, ≈ −1.5 at q = 0.27, between −1.75 and −2.0 at q = 0.41, and between −2.0 and −2.25 (one-sided) at q = 0.5. In all cases q_c ξ₁(q=0) ≈ 5–9.5 (corrected after adversary, see [adversary/ATTACK.md](../adversary/ATTACK.md)). Adversary's independent iDMRG at V = −1.5: an unlocked seed relaxes to the locked state at q = 0.203 (same E to 5e-8), so q_c(−1.5) > 0.203 [checked]. q = 0.339 and 0.406 look unlocked (ξ1 > ξ0, lower dmrg-estimated E), which supports q_c < 0.339. The point value 0.27 rests on the a/ξ_χ² extrapolation. | [numerical] |
| 6 | **One-loop prediction** (fragility.py, bare Fermi data, Λ = half separation): q_c^{1L} = 0.039, 0.068, 0.094, 0.121 and 0.146 at V = −1.0, −1.25, −1.5, −1.75 and −2.0. At fixed q: V_c^{1L} = −1.25 (q=0.068), −1.87 (0.136), −2.66 (0.203), −3.39 (0.271). With Λ = 0.1, q_c^{1L} is ≈ 3.7× smaller still (0.014 to 0.040). | [heuristic RG] |
| 7 | **Calibration: the one-loop criterion is optimistic.** It predicts gaplessness in regions where the system is actually gapped. Measured against the one-loop q_c with Λ = half separation, the true q_c is larger by a factor ≈ 3.1 ± 0.3, consistently across V = −1.25 to −2 (2.9–4.0, ≈2.9, 2.8–3.4, 2.8–3.4). With Λ = 0.1 the factor is ≈ 10–14. At fixed q, the true critical |V| is smaller than one loop's by a factor of 2.1 (q = 0.20) and 2.3 (q = 0.27). At q = 0.41 one loop predicts no gap at all before the forward vertex leaves weak coupling. In RG time, the switch-off must move from ℓ_q = ln(Λ/q) to ≈ ℓ_q + 1.1 (Λ = half separation) or ℓ_q + 2.4 (Λ = 0.1). The factor 3.1 is calibrated only at strong coupling (ℓ* ≤ 2.3). It combines ξ_true/ξ^{1L} ≈ 2.2, a beyond-one-loop flow-time correction that for a marginal flow varies like e^{O(ln 1/g)} and is unknown at weak coupling, with the C–IC factor q_c ξ. At V = −1.5 the robust range is 2.2–3.6 (corrected after adversary, see [adversary/ATTACK.md](../adversary/ATTACK.md)). | [numerical] vs [heuristic RG] |
| 8 | **Part of the miss is one-body.** Self-consistent Fock (`hf.py`) reduces q by ×0.63 at V = −1.5 (attraction), because the Fock term renormalises the chirality invariant. It increases q for V > 0 (×1.6 at V = +1, and a Lifshitz transition to 2 Fermi points for φ ≥ 0.3, V = +2). One loop on HF-dressed Fermi data (`hf_oneloop.py`) gives V_c = −1.10, −1.45, −2.05, −2.65 at q = 0.068, 0.136, 0.271, 0.406. That is still optimistic: true V_c is −1.5 against −2.05 at q = 0.27, and −1.75 to −2 against −2.65 at q = 0.41. This is a factor ≈ 1.3–1.4 in V and ≈ 1.6–1.9 in q. | [mean field] + [heuristic RG] |
| 9 | **Higher-order processes do not matter here.** At ν = 1/4, the 16-fermion umklapp l = (4,−4,4,−4) is exactly resonant for every φ (Luttinger's theorem), but its free dimension is 32. The nearest sextic for φ = 0.1 has mismatch 0.0043 and free dimension 7. Both are irrelevant at any coupling reached here, and no locking was seen that the Cooper channel does not explain. The beyond-one-loop effect is the non-perturbative C–IC locking of the *same* Cooper channel, plus the HF renormalisation of q. It is not a new process. | [exact] (kinematics) + [numerical] |
| 10 | **Corrected after adversary, see [adversary/ATTACK.md](../adversary/ATTACK.md).** The original estimate (quoted at the end of this cell) carries a strong-coupling factor to ℓ ≈ 6, g ≪ 1, and is an extrapolation only. A more robust kinematic reading uses only the C–IC fact: the Cooper phase locks iff the flow becomes strong at a momentum scale ≳ q/(5–9.5). That is where the chiral_rg theorem's Lemma 5 puts its infrared cutoff, r₀ ≤ γ/8. Lemma 5 itself (pure momentum conservation) is untouched by this calibration, and its scale choice ℓ_q + ln 8 already contains the toy's shift. What the toy refutes is only the one-loop "switch off at ℓ_q" heuristic used for numerical t_c. Beyond-one-loop C–IC physics must be excluded in the theorem's crude integration of the ≈ 13 scales above γ/8 (λ(ℓ_q + 2) small, with a constant the toy cannot give). With ℓ = ln(8Λ/γ) = 8.33 one gets 1.13e-4 → ≈ 1.0e-4. Original text: implication for d = 8 (extrapolation, not tested): with t_c ∝ ℓ_q^{-1/2} (degree-two flow, ℓ* = s*/(C t²)), the n = 2 COEFFICIENT member with Λ = 0.1 and Δ_ps = 1.92e-4 has ℓ_q = 6.25. Using the toy shift (q_c ≈ 3.1·(sep/2)·e^{−ℓ*}, sep/2 = 0.41) gives an effective ℓ_q ≈ 8.8, so t_c falls by ≈ 0.84, e.g. 1.13e-4 → ≈ 0.95e-4. The log makes the correction mild. The fragility caveat about Hartree–Fock shrinking the margin adds to it, and for n = 2 that margin bound (t ≲ 4e-5) is already the tighter one. | [heuristic] + [extrapolation] |

### g_c(q) summary (V < 0, ν = 1/4)

| V | q_c numerics | q_c one loop, Λ = sep/2 | q_c one loop, Λ = 0.1 | ratio (sep/2) | ξ₁(q=0) | ξ₀^{1L} |
|---|---|---|---|---|---|---|
| −1.0 | ≲ 0.17 (unresolved) | 0.039 | ≈ 0.014 | — | ≳ 60 | 25 |
| −1.25 | 0.20–0.27 | 0.068 | 0.017 | 2.9–4.0 | 35 | 16–19 |
| −1.5 | ≈ 0.27 | 0.094 | 0.026 | ≈ 2.9 | 23 | 10 |
| −1.75 | 0.34–0.41 | 0.121 | 0.033 | 2.8–3.4 | 18 | ~8 |
| −2.0 | 0.41–0.50 | 0.146 | 0.040 | 2.8–3.4 | 13 | 6.3 |

## Evidence details

Estimators (from `../../c_numerics_20261211/pipeline/`):
* **c_fes**: `cfit.c_fes`, with S averaged over the 8 bonds of the unit cell and ξ_χ = max(ξ₀, ξ₂) taken from the
  charge-0 and charge-2 transfer-matrix sectors.
* **ξ₁**: the correlation length in the charge-1 sector, i.e. the single-fermion correlation. It is finite when the
  relative (Cooper) phase is pinned, Luther–Emery-like, and grows ∝ ξ_χ in the c = 2 phase. "Locked" means
  ξ₁/ξ_χ < 0.6 and decreasing with χ.
* **Free-fermion control** (V = 0, χ = 32–128): E = −0.516039 against the exact −0.516082, and c_fes = 2.0
  (`data/test_p0_V0.0.json`).
* **Unit cell**: Lu = 8 sites with 2 particles. A 4-site cell with 1 particle gave a wrong energy (−0.5102), so it was
  not used.

**Branch selection.** Near q_c, iDMRG from a cold start at small χ (ξ_χ q ≲ 1) lands in the locked branch. At larger
χ it may jump to the unlocked one, and some of those jumps were *higher* in energy than the previous χ (non-variational,
stuck). So the boundary is decided on energies, as follows:
* `branch.py` seeds from a converged unlocked state (V = 0) or a locked state (V = −2) at the same φ, then runs
  χ = 96, 128 (160) without the mixer.
* `compare.py` extrapolates each branch with E(χ) = E∞ + a/ξ_χ². For c = 2 and V = 0 this ansatz holds:
  a ≈ 0.087 at χ = 32, 64, 128.

Examples, as (q, V):
* (0.136, −1.0) and (0.136, −1.25): the unlocked seed relaxes into the locked state, with the same E and ξ₁.
* (0.136, −1.5): the unlocked seed (`warm.py`) relaxes into the locked state at the same energy, −0.6247577.
* (0.271, −1.5): the locked state persists to χ = 160 (ξ₁ = 19.5, ξ_χ = 152, c_fes(64–160) = 1.03). The unlocked
  seed stays unlocked: E(160) = −0.6243669, ξ₁ = 385, ξ_χ = 312. The extrapolated energies agree to 3e-6, so this
  point is the transition.
* (0.339, −1.5): the unlocked E∞ is lower by 2e-4. At χ = 128 both seeds converge to the unlocked state.
* (0.271, −1.25): both seeds give unlocked, E(128) = −0.603058, below the locked E∞ estimate of ≈ −0.60300.
* (0.203, −1.25): locked, but marginal (ΔE∞ = −9e-6).
* (0.339, −1.75) and (0.406, −2.0): the unlocked seed relaxes into the locked state.
* (0.406, −1.75) and (0.500, −2.0): unlocked, with ΔE∞ = +1.3e-4 and +9e-5. In both cases the cold start had stayed
  in a *metastable locked* state up to χ = 96. So cold-start verdicts are not reliable on either side; only
  two-seed energy comparisons are used for q_c.
* The cold start at (0.237, −1.25) jumped at χ = 96 to a non-variational state and is ignored.

Data: `data/idmrg_*.json` (cold-start χ series), `data/branch_*.json`, `data/warm_*.json`, `data/summary.json`
(`analyze.py`), `data/compare.json`, `data/oneloop.json`, `data/hf.json`, `data/hf_oneloop.json`,
`data/higher_order.json`. Total < 1 MB.

## Scripts and runtimes

Use `OMP_NUM_THREADS=1`. The machine was shared and 1.5–2× oversubscribed, so the runtimes below are wall-clock under
that load.

| script | what | runtime |
|---|---|---|
| `band.py` | Fermi points, velocities and q(φ) | 1 s |
| `oneloop.py`, `oneloop_scan.py` | fragility.py flows: q = 0 ℓ*(V) and V_c(q) for Λ = sep/2 and 0.1 | ~6 min |
| `hf.py`, `hf_oneloop.py` | self-consistent Fock Fermi data, and one loop on them | 5 s, ~3 min |
| `higher_order.py` | smallest mismatches of all 4- to 16-fermion neutral processes | 10 s |
| `toy_dmrg.py`, `batch.py` | iDMRG (tenpy 1.1.1, U(1), Lu = 8, χ = 32–96, two-site, mixer at the first χ) | 3–10 min per (φ,V) |
| `warm.py`, `branch.py` | seeded runs for branch selection | 5–15 min each |
| `analyze.py`, `compare.py` | c_fes, ξ₁ extrapolation, branch energies | seconds |

## Caveats and main objection

* **The calibration window is strong coupling.** The dimensionless vertex is 0.2–0.45 and ℓ* ≈ 1–2.3, because
  ξ ≲ 100 is all iDMRG can resolve. The d = 8 use is at ℓ_q ≈ 6. The C–IC factor q_c ξ_gap ≈ 5–9.5 (corrected after adversary, see [adversary/ATTACK.md](../adversary/ATTACK.md)) is a field-theory
  number that should carry over, but it depends on the Luttinger parameter of the relative mode, which differs
  between the two settings. The factor 2 between one loop's ξ₀ and the true ξ at q = 0 is a strong-coupling number
  and may shrink at weak coupling.
* V ≤ −2.5: the Luttinger matrix is non-positive (compressibility instability at RPA level). V = −3 gave erratic
  iDMRG and is excluded. The boundary was mapped only for −2 ≤ V ≤ −1.
* V > 0 boundary at q > 0 is **unresolved**. One loop gives q_c^{1L}(V=+3) = 0.013. At q = 0.068, cold and seeded runs
  give non-variational sequences: E(χ=96, 128) lies above E(χ=64), so these runs are not trustworthy. HF makes q grow
  with V > 0 and can trigger a Lifshitz transition. For V > 0, only the q = 0 lock (claim 3) is reported.
* **Energy estimates in jumped/seeded runs** (corrected after adversary, see [adversary/ATTACK.md](../adversary/ATTACK.md)): for a non-canonical unlocked seed at (0.271, −1.5), tenpy's iDMRG energy differed from the explicit ⟨H⟩ by up to 1e-3. The 3e-6 branch degeneracy behind q_c(−1.5) ≈ 0.27 must be re-checked with explicitly evaluated energies. Only the bracket q_c ∈ (0.203, 0.339) is independently supported.
* Toy ≠ member: the d = 8 members have velocities ~1e-4, Λ = 0.1, and different vertex structure (forward/Cooper
  ratio). The toy tests the *criterion*, not the members.
