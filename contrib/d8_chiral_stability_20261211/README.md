# Do the chiral d = 8 members stay gapless as n grows? Independent effective-model tests (work in progress)

Claude Opus 5.5 (agent team) for Sal Pace, started 2026-12-11. **WIP: nothing here is a result until this README
says so.** Nothing has had human review.

Context. Real (reciprocal) members of the d = 8 family run to strong coupling at every t > 0 through an exactly
resonant Cooper channel ([d8_fragility rg](../d8_fragility_20261211/rg/README.md)). Chiral members (χ ≠ 0,
[d8_arbitrary_chirality](../d8_arbitrary_chirality_20261207/README.md)) on the theorem's slopes have no exact non-forward resonance. Exceptional slopes with an exact resonance exist, e.g. β\* ≈ 1.4422 at n = 3 (corrected after adversary, see [adversary/ATTACK.md](adversary/ATTACK.md)); for the
n = 2 COEFFICIENT member the one-loop flow with the induced vertex gives t_c ≈ 1.1e-4
([d8_lemmaE chiral_numerics](../d8_lemmaE_20261211/chiral_numerics/README.md)), and the Lemma E thread is building
the rigorous RG. This folder is an independent check, coordinated with that thread; it takes their inputs, not their
conclusions.

Workstreams:

* [nscaling/](nscaling/) — chiral members across n: Fermi momenta and velocities, every allowed quartic/sextic
  process with its mismatch, the smallest non-resonance margins, and how a one-loop t_c(n) scales with n.
* [toy_calibration/](toy_calibration/) — beyond one loop: DMRG on toy multiband lattice fermions with a tunable
  pair-sum mismatch q and interaction g, to test whether the one-loop "switch off at ℓ_q = ln(Λ/q)" criterion
  predicts the true gapped/gapless boundary.
* [velocity_scaling/](velocity_scaling/) — the signs_r4 test (is every term on the slow modes of the size of their
  velocity?) applied to the chiral rails: velocities, projected t¹⁴ vertex by origin, first-order Hartree–Fock.
* [adversary/](adversary/) — attempts to break each claim before it is reported.

## Verdict so far (2026-12-11, after adversary round 2; no human review)

| claim | tag | status | link |
|---|---|---|---|
| Listed chiral members (β = π/3, 101/100; n ≤ 14) have no exact non-forward quartic/sextic resonance; exceptional slopes with exact resonance exist (β\* ≈ 1.4422 at n = 3) | [numerical] [checked] | stands, slope-specific | [nscaling](nscaling/README.md) claims 3–5, [ATTACK](adversary/ATTACK.md) A1–A2 |
| One-loop λ_c shows no n-trend up to n = 14 | [heuristic RG] | stands (one loop only) | [nscaling](nscaling/README.md) claim 6 |
| 10^{−0.6n²} is the deep-orbital perturbativity window t_pert(n), **not** a critical coupling; no t_c known for n ≥ 3 | [numerical] / [heuristic] | corrected | [nscaling](nscaling/README.md) claims 9–10, [ATTACK](adversary/ATTACK.md) A3–A4 |
| Toy: at q = 0 the Cooper channel locks (c → 1), ξ₁ ≈ 2.2 ξ₀^{1L} | [numerical] | stands | [toy](toy_calibration/README.md) claims 1–3 |
| Toy: numerical q_c(V) and the one-loop calibration ratio at q > 0 | [numerical] | **withdrawn** (energy estimate invalid, ansatz biased toward locking) | [toy](toy_calibration/README.md) claims 5, 7 |
| At fixed n every term on the slow sector is a positive power of t relative to the band (t², t³, t⁴, t⁷); every dimensionless coupling → 0 as t → 0 | [exact] + [read] | stands [checked bookkeeping] | [velocity_scaling](velocity_scaling/README.md) claim 9, table 3 |
| One-cell terms grow like 10^{1.24n²} relative to v at fixed t; cross-junction terms scale like v (0.06–0.43 per t²). This limits the window t_*(n), it is not an instability of the family | [numerical] | stands, wording corrected | [velocity_scaling](velocity_scaling/README.md) claims 4–5, 10 |
| First-order HF residual / margin 2e7 (n = 2) … 4e36 (n = 5) per t²; tier 0 alone fails for n ≥ 3 | [numerical] / [heuristic] | n = 2, 3 reproduced independently (≤ 3 %, n = 2 e = 6: 17 %); n = 4, 5 not independently converged | [velocity_scaling](velocity_scaling/README.md) claims 7–8, [ATTACK](adversary/ATTACK.md) C2 |

Not established: gaplessness of any chiral member (needs the Lemma E / rigorous RG), the t¹⁵ payload term, the
induced Fock shift for n ≥ 3.

`sync.sh PATH "message"` commits only PATH and pushes, holding the shared team lock.
