# velocity_scaling: does every term on the slow modes of the chiral d = 8 members scale like their velocity?

2026-12-11. Claude Opus 5.5 (agent "velscale" of the d8_chiral_stability team) for Sal Pace. **Status: complete for
this round; attacked by the team adversary in round 2 ([adversary/ATTACK.md](../adversary/ATTACK.md), section C): t-power bookkeeping and the n = 2, 3 HF numbers stand, with small corrections to claim 7 and table 4. No human review.** Tags follow CONTRIBUTING, plus the team's [exact] (exact given
the stated inputs), [heuristic RG] and [heuristic]. [read] means read in the repository file that is linked.

**The test** ([signs_r4](../../d4_nn_unbounded_20261211/signs_r4/README.md), result 4–5). A slow velocity alone does
not lower c: the SU(n) t-J chain keeps c = n for every J > 0. c is lost only when some term acting on the slow modes
does **not** scale with their velocity, so that g/v grows. Examples are splittings between Fermi points, like-favouring
contacts, and locking terms of fixed size. Here I apply that test to the chiral rails of
[nscaling](../nscaling/README.md): a = 4, w = 1/2, termination 1, D = 4^(n+4), u = 10^-e |T00|, χ = (π/3)u.

## Verdict

* **In t at fixed n the test passes.** Nothing acts on the slow sector at a lower power of t than the band t¹².
  Every payload-dependent correction comes with a positive power relative to the band: t² (the t¹⁴ vertex and its
  Hartree–Fock shift), t³ (t¹⁵, coefficient unknown), t⁴ (the induced vertex and the induced Fock shift), and t⁷
  (endpoint exchange). The band and the slow velocity are both ∝ t¹² with a t-independent ratio. So every
  dimensionless coupling → 0 as t → 0 at fixed n. None stays finite relative to v, and the signs_r4 failure mode
  does not occur along t → 0.
* **In n at fixed t the test fails for every one-cell term.** The giant right-cell terms (tier 0, c01 n_R0 n_R1, and
  its partners in the hierarchy) do not scale with the slow velocity. Their size relative to v grows like 10^{1.24 n²}
  per t². The same holds for their Hartree–Fock shift, relative to the Fermi-point margin q, and for the induced
  vertex (per t⁴, about 10^{2.5 n²}). The **cross-junction** terms do scale with v: their dimensionless size per t² is
  0.06–0.43 for n = 2…5, with no n-trend.
  This is a statement about one fixed t across members. It is **not** an instability of the family: t (the coupling
  of each member) can be chosen per n, and at its own t ≤ t_*(n) every member passes the test (next bullet, claim 10)
  (corrected after adversary round 2).
* **Consequence for "F stays gapless".** A member is in the controlled regime only for t ≲ t_*(n). In order of which
  bound binds first, t_*(n) is set by deep-orbital perturbativity t_pert (n ≥ 3), then the Hartree–Fock margin, then
  the flow and forward (Luttinger) positivity. It shrinks like 10^{-0.6n²}. Below t_*(n) every dimensionless coupling is small,
  and along t = t_pert(n) they even decrease with n (table 4). So the slow velocities themselves are not an
  obstruction. What a growing-c family needs is a schedule t_n ≲ 10^{-0.6 n² - 1.5n + 1}, a super-exponential
  microscopic hierarchy. This is not a proof of gaplessness: the infrared still needs the Lemma E / RG control, and t¹⁵ is
  open.

## Claims

| # | claim | tag |
|---|---|---|
| 1 | **The slow modes.** For every chiral rail member, n = 2…14 (19 members), all Fermi points lie on the last orbital n−1 (weight ≥ 0.999). Orbitals 0…n−2 are gapped, and orbital 0 is a half-filled wide band (⟨n₀⟩ − ½ = 6e-5 (n = 2, e = 4) … < 1e-16 (n = 5, e = 18), from `hf_shift.py`). | [numerical] (nscaling Fermi data, re-read) |
| 2 | **Velocity scaling.** The physical velocity is v = t¹²\|T00(n)\| v̂. Here \|T00(n)\| ≈ 10^{−1.20n² − 7.2n − 14.1} in λ²g² units (n = 2…12), and v̂ is independent of t. On the small-u plateau v̂_min ≈ 10^{−3.95n + 4.4} (n = 2…10), i.e. about T_{n−1,n−1}. Relative to the band scale \|T00\| the slow modes are therefore slower by about 10⁴ per bit; this hierarchy comes from n, not from t. | [numerical] |
| 3 | **Hierarchy within a member is mild.** v_min/v_max is 0.77–0.99 on plateau members for n ≤ 10, and 0.014–0.34 at members with fresh crossings (n = 11, e = 41: 0.014; n = 12: 0.040; n = 14: 0.065). That is at most a factor of 70 between Fermi points, against 10⁴ per orbital between orbitals. It changes the dimensionless couplings through (v_a v_b v_c v_d)^{1/4} by at most that factor, and it sets which point goes soft first in the Luttinger matrix. | [numerical] |
| 4 | **Projected t¹⁴ vertex by channel (table 2).** For n = 2…5, forward g2, forward g4, LR←LR non-forward (pair tunnelling / Cooper / exchange) and the kept RR↔LL (k↔π−k) chords all have the **same order**, as for a contact interaction: 7e6 (n = 2), 4e12 (3), 3e18–8e20 (4), 4e28–3e34 (5) per t². The one-cell (right-cell) monomials give all of it to < 1e-6 relative, and tier 0 alone gives it to ≤ 1.1 %, which agrees with nscaling claim 7. | [exact] vertices + [numerical] projection |
| 5 | **The cross-junction part scales like v.** Every monomial that touches both cells has coefficient ≤ 0.122\|T00\| for every n. On the Fermi points it gives a dimensionless vertex of 0.06–0.43 per t² for n = 2, 3, 4 and 5, with no trend. It is the only part of the t¹⁴ vertex that passes the signs_r4 test in n. | [numerical] |
| 6 | **Forward sector alone (like-favouring / demixing test).** With the full forward g2 and g4 on all Fermi points, the Luttinger matrix diag\|v\| + s sᵀ Re Γ_abab t²/2π stops being positive at t_LL = 2.1e-4, 2.6e-4 (n = 2), 3.3e-7 (n = 3), 3.4e-11, 6.5e-11, 4.1e-10 (n = 4) and 6.0e-18, 3.6e-15 (n = 5). That is 1–3× the one-loop first-order t_c, and above t_pert for n ≥ 3. A forward-scattering (demixing) instability therefore exists at the same order as the flow instability, but only outside the controlled window. | [numerical] / [heuristic] |
| 7 | **First-order Hartree–Fock shifts (`hf_shift.py`; mpmath, every H4 monomial, N = 8192 k-points, N = 4096 agrees to ≤ 8 % except n = 2 e = 6).** The common part is absorbed by one μ. The residual Fermi-point shift, in units of the smallest non-forward margin q4_min, is δk_res/q = 2e7–2e8 (n = 2; n = 2 e = 6: 2.4e7, see below), 2e14–5e14 (3), 1e20–4e22 (4) and 2e31–4e36 (5) **per t²**. This gives t_HF (|δk_res| < q/4) = 3.3e-5, 1.0e-4 (n = 2), 2–3e-8 (3), 2.6e-12–4e-11 (4) and 2.4e-19, 1.2e-16 (5). Validation: on the n = 2 COEFFICIENT member the script reproduces chiral_numerics: net shift 22.1 t² (their 22), unshifted \|δk\| = 1.25e5 t² (their 1.25e5), and residual 64 t² (their 70 with self-consistent μ). **(Corrected after adversary round 2.)** An independent recomputation (`../adversary/adv_hf_check.py`: Gauss–Legendre with breakpoints at the Fermi points, quasiparticle energy as the derivative of the Wick energy) gives δk_res/q = 2.27e8 (n = 2 e = 4), 2.38e7 (n = 2 e = 6; the N = 8192 midpoint value 2.0e7 is not converged, N = 4096 gave 4.8e7), 2.18e14 (n = 3 e = 9) and 4.55e14 (n = 3 e = 10), i.e. agreement to ≤ 3 % except n = 2 e = 6 (17 %). n = 4 e = 14 agrees (1.39e20) only at the adversary's finest grid; n = 5 was not reproduced (deep-orbital occupations vary on scales ~\|T_jj\| near \|k\| = π/2 and the residual is a 1e-8 cancellation), so the n = 5 entries are not independently checked. The single μ is legitimate: payload number is conserved, so μ is fixed by the filling, and the minimal quartic mismatch is nearly μ-independent anyway (Σ s_a/v_a ≈ 0 over its four points). The per-point criterion |δk| < q/4 is **not** a safety margin: the four shifts add, and first-order HF closes the minimal margin outright at t_res = 1.03–1.10 t_HF (n = 2 e = 6, n = 3) and 3.2 t_HF (n = 2 e = 4). | [numerical] / [heuristic] (HF) |
| 8 | Tier 0 alone does **not** reproduce the HF shift for n ≥ 3. Its Hartree part is cancelled by the one-body coefficients of the other tiers, to 1e-2 … 1e-8. Any HF or induced-Fock estimate for n > 5 that extrapolates c01 alone is therefore unreliable. The vertex extrapolation (claim 4) is not affected. | [numerical] |
| 9 | **t powers (table 3).** Nothing payload-dependent occurs below t¹²: t¹⁰ = λ²g⁰ is the scalar k₀I, g¹ and g³ vanish ([vertices](../../d8_fragility_20261211/vertices/README.md) validation, [exact]), u and χ are scheduled as uτ, χτ with τ = t¹² ([NORMAL_FORM](../../d8_microscopic_matching_20261207/NORMAL_FORM.md), [read]), and payload number is conserved to every order ([read], NORMAL_FORM "Charge"), so no number-changing terms exist. Relative to the band, every remaining payload-dependent term has power t², t³ (t¹⁵, payload dependence uncomputed), t⁴ or higher. | [exact] + [read] |
| 10 | **Along the edge t = t_pert(n)**, the dimensionless sizes are as follows. First-order vertex: 2e-2 (n = 2), 8e-6 (3), 5e-9 (4), 2e-9 (5), 5e-17 (6), 2e-23 (8), 9e-26 (10), 4e-44 (14). Induced vertex: 5–6 (n = 2, which is why the flow binds there), 2e-2 (3), 5e-6 (4), 2e-6 (5), 2e-13 (6), 2e-20 (8). HF residual over q: 0.4 (n = 2), 4e-4 (3), 2e-7 (4), 4e-7 (5). All of these decrease with n, so on that schedule nothing grows relative to the slow velocity. (n > 5 uses nscaling's c01 extrapolation, so the vertex there is [extrapolation].) | [numerical] + [extrapolation] |

## Table 1. Velocities (β = π/3, v̂ in \|T00\| per unit cell momentum) [numerical]

| n | e | F | v̂_min | v̂_max | v_min/v_max | Fermi orbital | max w₁ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 4 | 2 | 8.1e-5 | 5.5e-4 | 0.148 | 1 | 1 |
| 2 | 6 | 2 | 3.0e-4 | 3.1e-4 | 0.987 | 1 | 1 |
| 3 | 9 | 3 | 3.2e-8 | 4.2e-8 | 0.767 | 2 | 7.4e-4 |
| 3 | 10 | 3 | 3.7e-8 | 3.8e-8 | 0.968 | 2 | 7.2e-4 |
| 4 | 12 | 3 | 3.8e-12 | 1.2e-11 | 0.315 | 3 | 5.6e-7 |
| 4 | 13 | 3 | 1.7e-12 | 4.9e-12 | 0.344 | 3 | 3.1e-7 |
| 4 | 14 | 2 | 4.7e-12 | 4.7e-12 | 0.991 | 3 | 5.6e-8 |
| 5 | 11 | 3 | 1.6e-12 | 5.8e-12 | 0.282 | 4 | 2.7e-7 |
| 5 | 18 | 3 | 5.5e-16 | 5.6e-16 | 0.973 | 4 | 1.4e-11 |
| 6 | 20 | 4 | 9.6e-21 | 1.7e-19 | 0.056 | 5 | 6.1e-15 |
| 6 | 21 | 4 | 5.4e-20 | 6.9e-20 | 0.785 | 5 | 3.2e-15 |
| 8 | 28 | 6 | 5.0e-28 | 2.0e-27 | 0.250 | 7 | 3.1e-22 |
| 8 | 30 | 4 | 7.7e-28 | 7.8e-28 | 0.982 | 7 | 4.4e-23 |
| 10 | 29 | 6 | 2.2e-30 | 1.0e-29 | 0.217 | 9 | 1.5e-24 |
| 10 | 38 | 6 | 7.5e-36 | 9.2e-36 | 0.809 | 9 | 1.1e-30 |
| 11 | 36 | 6 | 3.1e-36 | 4.8e-36 | 0.637 | 10 | 5.9e-31 |
| 11 | 41 | 9 | 1.5e-41 | 1.1e-39 | 0.014 | 10 | 1.8e-34 |
| 12 | 40 | 7 | 2.1e-41 | 5.2e-40 | 0.040 | 11 | 8.7e-35 |
| 14 | 47 | 7 | 1.2e-48 | 1.9e-47 | 0.065 | 13 | 2.8e-42 |

## Table 2. Projected t¹⁴ vertex per t², dimensionless Γ/(2π(v_a v_b v_c v_d)^{1/4}) [numerical on exact/arb H4]

"Kept" means mismatch < Λ, so the term enters the patch RG. "osc" is the largest non-forward term with mismatch ≥ Λ.

| n | e | F | forward g2 | forward g4 | LR←LR kept | RR↔LL kept | max osc | cross-junction only (max) | cross g2 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 4 | 2 | 1.2e7 | 1.0e7 | 4.5e6 | – | 1.1e7 | 0.07 | 0.07 |
| 2 | 6 | 2 | 7.3e6 | 7.3e6 | 7.3e6 | 7.3e6 | 7.3e6 | 0.06 | 0.06 |
| 3 | 9 | 3 | 4.8e12 | 4.3e12 | 4.3e12 | – | 4.5e12 | 0.11 | 0.11 |
| 3 | 10 | 3 | 4.4e12 | 4.3e12 | 4.3e12 | 4.3e12 | 4.3e12 | 0.11 | 0.11 |
| 4 | 12 | 3 | 8.0e20 | 4.1e19 | 1.2e20 | – | 3.5e20 | 0.16 | 0.16 |
| 4 | 13 | 3 | 1.4e20 | 5.6e19 | 2.4e19 | – | 9.7e19 | 0.27 | 0.27 |
| 4 | 14 | 2 | 3.2e18 | 3.0e18 | 3.0e18 | 3.0e18 | 3.1e18 | 0.20 | 0.20 |
| 5 | 11 | 3 | 2.6e34 | 1.8e33 | 4.0e33 | – | 1.2e34 | 0.09 | 0.09 |
| 5 | 18 | 3 | 3.7e28 | 3.5e28 | 3.5e28 | 3.5e28 | 3.6e28 | 0.43 | 0.43 |

The fit over all members with C1 (nscaling table 2, n = 2…14) is log10 C1 ≈ 1.24n² − 0.93n + 3.9. For comparison,
log10(c01/\|T00\|) ≈ 1.20n² + 3.0n − 3.0. The Fermi-orbital weights on orbitals 0 and 1 (∝ v̂) roughly cancel the
1/v, so the dimensionless vertex grows like c01/\|T00\| itself.

## Table 3. Every term on the slow sector: size relative to v, and its t and n scaling

The band scale t¹²\|T00\| is 1. "Per tᵖ" means the dimensionless coupling is K(n)·tᵖ.

| term | t power relative to the band | K(n), n = 2 … 5 | n-scaling at fixed t | scales like v? | verdict |
|---|---|---|---|---|---|
| band, uτ, χτ (defines v, q) | t⁰ | v̂ ≈ 10^{−3.95n+4.4} | — | — | free c = F [numerical, effective_d8] |
| lower orders (t¹⁰ scalar, odd g, λ pins) | — | 0 on the code | — | — | absent [exact]/[read] |
| t¹⁴ one-cell vertex: g2, g4, Cooper/pair-tunnelling, exchange, k↔π−k chords | t² | 7e6, 4e12, 3e18–8e20, 4e28–3e34 | ≈ 10^{1.24n²} | **no (in n)**; yes in t | harmless for t < t_*(n) |
| t¹⁴ cross-junction vertex | t² | 0.06–0.43 | flat | **yes** | harmless while t ≲ 1 |
| forward-only Luttinger positivity (demixing) | t² | t_LL = 2e-4, 3e-7, 3e-11–4e-10, 6e-18–4e-15 | t_LL ∝ C1^{−1/2} | no (in n) | lost only above t_pert (n ≥ 3) |
| first-order HF residual (after μ), over q | t² | 2e7–2e8, 2e14–5e14, 1e20–4e22, 2e31–4e36 | super-exponential | no (in n) | t_HF > t_pert for n ≥ 3 |
| induced −c²χ₀₀ vertex (orbital 0 integrated) | t⁴ | 1.4e18, 6.8e33, 2e52–1e53, 6e76–3e80 (proxy κc01²) | ≈ 10^{2.5n²} | no (in n) | binds at n = 2 (t_c 1.5–2.5e-5); below t_pert harmless for n ≥ 3 |
| induced Fock one-body shift | t⁴ | n = 2 COEFFICIENT: 1.8e13 t⁴ in δk (chiral_numerics) | ∝ c01², not computed for n ≥ 3 | no (in n) | open for n ≥ 3 |
| deep-orbital perturbativity t²c01χ₀₀ (orbital 0), t²c01χ₁₁ (orbital 1) | t² | t_pert = 4.3e-5, 1.3e-9, 2.5e-15, 3.0e-22 | 10^{−0.6n²} | — | sets the window for n ≥ 3; orbital 1 lowers it about 11× (adversary A3); deeper orbitals j = 2…n−2 are weaker by the proxy \|c_{0j}\|/\|T_jj\| (n = 4: 2e25 vs 8e31 for orbital 1; n = 5: 9e37, 1e30 vs 6e45), so orbitals 0, 1 bind (corrected after adversary round 2) |
| t¹⁵ payload-dependent (λ³) | t³ | **uncomputed**; possibly 0 at g⁰, then t¹⁷ ([heuristic], chiral_numerics §4) | unknown; one-cell excursions could carry a giant prefactor as at t¹⁴ | unknown | open |
| endpoint-exchange rotation | t⁷ (energy −2χ²t¹⁹) | χ̂²\|T00\| | tiny | yes | negligible [read] |
| number-changing / non-conserving | — | 0 to all orders | — | — | absent [read] |
| parity (XOR) term | t² | it is tier 0 (row 3) | — | — | as row 3 |

## Table 4. Thresholds (β = π/3) [numerical / heuristic RG]

| member | C1/t² | δk_res/q per t² | C2/t⁴ | t_LL | t_HF | t_flow (first order, nscaling) | t_pert |
|---|---:|---:|---:|---:|---:|---:|---:|
| n2 e4 | 1.2e7 | 2.3e8 | 1.7e18 | 2.1e-4 | 3.3e-5 | 2.4e-4 | 4.3e-5 |
| n2 e6 | 7.3e6 | 2.4e7 (corrected after adversary round 2) | 1.4e18 | 2.6e-4 | 1.0e-4 | 1.0e-4 | 4.3e-5 |
| n3 e9 | 4.7e12 | 2.2e14 | 6.8e33 | 3.3e-7 | 3.4e-8 | 1.6e-7 | 1.3e-9 |
| n3 e10 | 4.3e12 | 4.4e14 | 6.8e33 | 3.3e-7 | 2.4e-8 | 1.3e-7 | 1.3e-9 |
| n4 e12 | 7.9e20 | 3.7e22 | 1.3e53 | 3.4e-11 | 2.6e-12 | 2.7e-11 | 2.5e-15 |
| n4 e13 | – | 3.2e22 | – | 6.5e-11 | 2.8e-12 | – | 2.5e-15 |
| n4 e14 | 3.1e18 | 1.4e20 | 2.5e52 | 4.1e-10 | 4.2e-11 | 1.5e-10 | 2.5e-15 |
| n5 e11 | 2.6e34 | 4.3e36 | 3.2e80 | 6.0e-18 | 2.4e-19 | 5.9e-18 | 3.0e-22 |
| n5 e18 | 3.7e28 | 1.7e31 | 6.1e76 | 3.6e-15 | 1.2e-16 | 1.4e-15 | 3.0e-22 |

For n ≥ 3 the ordering is t_pert ≪ t_HF < t_flow ≈ t_LL. Within the window t < t_pert every listed coupling is small
(claim 10).

## What this means

1. **In the signs_r4 sense the slow velocities are an estimation problem, not an obstruction.** At fixed n,
   every term on the slow modes has a positive power of t relative to the band, so the controlled window is
   nonempty for every n.
2. **The terms that fail the test are the one-cell (right-cell) excursion terms.** They are large relative to v
   because the band requires a carrier to cross the whole cell, while these terms do not
   ([vertices](../../d8_fragility_20261211/vertices/README.md) §5). They are local, same-cell density contacts
   on the deep orbitals 0 and 1. They reach the Fermi orbital through hybridisation weights. At fixed t they grow
   like 10^{1.24n²} relative to v, so at any fixed t all members beyond some n are outside the controlled regime (outside control, not shown gapped; each member keeps its own window t < t_*(n)) (corrected after adversary round 2). If
   the forward part dominates there, the first instability is of demixing type (claim 6). This is the "like-favouring
   contact of fixed size" mechanism, here along n rather than along t.
3. **Requirement on a growing-c family:** t_n ≤ t_pert(n) ≈ 10^{−0.6n² − 1.5n + 1}, with D = 4^{n+4}. At fixed D,
   nscaling's caveat makes the law exponential. The user's priorities count this as microscopic coefficient
   hierarchy, distinct from emergent small velocities.
4. **Open.** First, the t¹⁵ payload term: its coefficient is unknown and a one-cell origin could make it giant,
   so it would enter as K₁₅(n)t³. Second, the induced Fock shift for n ≥ 3, where tier-0 extrapolation fails
   (claim 8). Third, HF beyond n = 5. Fourth, a rigorous infrared (Lemma E thread). None of these changes the
   t-power bookkeeping unless a payload-dependent term at t¹³ or lower is found, and none is allowed by claim 9.

## Files and reproduction (from this folder, `OMP_NUM_THREADS=1`; numpy, mpmath, the d8_fragility rg tool unchanged)

| script | what | runtime (shared 4-core box) |
|---|---|---|
| `velocities_vertices.py` | velocities of all nscaling Fermi files → `data/velocities.json`; projected H4 by channel and by origin (all / tier 0 / one-cell / cross) → `data/vertex_channels.json` | 1 s |
| `hf_shift.py FERMI MODEL N [u chi]` | first-order HF of the full H4, single μ → `data/hf_<member>_N<N>.json`, `logs/hf_*.log` | N = 8192: 10 s (n = 2), 40 s (3), 45–85 s (4), 120–140 s (5) |
| `summary.py` | Luttinger positivity t_LL, tables, fits → `data/summary.json` | 1 s |

Validation run: `python3 hf_shift.py ../../d8_fragility_20261211/rg/fermi_model_coef_n2.json ../../d8_fragility_20261211/vertices/model_coef_n2.json 4096 1e-6 1.01e-6` (3 s).
Inputs (read only): `../nscaling/data/{fermi_chiral_*,model_chiralrail_*,tc_*}.json`.
