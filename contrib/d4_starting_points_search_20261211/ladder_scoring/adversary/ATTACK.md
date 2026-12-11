# Adversarial review: ladder_scoring/ladder_fd (m = 3 total c, finite density)

Status: FINAL for this pass. Adversary agent, Claude Opus 5.5, for Sal Pace, 2026-12-11. Nothing here has had human review.
Target: [../ladder_fd/NOTES.md](../ladder_fd/NOTES.md) claims L1–L3. Context: ladders_r2 README and adversary M1.

**Independence.** All analysis code here is my own (`legs.py`, `ladk.py`, `zm.py`, `zm2.py`, `twobody.py`,
`analyse.py`). Nothing from ladder_fd or `lad.py` is imported. The only teammate import is the model definition
`ladders_r2/mixing/effmodel_contacts.build`, used read-only in `check_build.py` as the reference.

**Model.** m = 3 leading two-leg residue ladder, t = 128/3 (r⁶ units), τ = t, W = 10t, X = −2t, Vp = Vm = V = −2.2t
(literal mixing point). `ladk.py`: own leg enumeration (blockade 1, 2, 4), restricted to residue contents (0, n₁, n₂);
T³ momentum k = 0 sector (representatives, orbit norms); numba CSR + scipy eigsh. Species twist: each hop j → j+3 of
a residue-r particle carries exp(3iφ_r/L). After the gauge B → −B every off-diagonal element is ≤ 0 (leg hop −t,
rung hop −τ, X = −2t), so the untwisted H is stoquastic and each content ground state is nodeless, hence at k = 0.

## Cross-checks [numerical]

* `check_build.py` → `data/check_build.txt`: own k = 0 ground energies equal the full real-space ground energies of
  `effmodel_contacts.build` to 1e-9 for (L, content) = (18, 011), (18, 022), (24, 022), (24, 013), (21, 023).
* Against ladder_fd: L = 24, 022, k = 0 dimension 742 and levels −3.438933, −2.264198, −2.200510, −2.123748 (identical
  to `spec_m3.jsonl`); L = 36, 033: E₀ = −5.0641856, Δ_s = 0.768544, C_s = 0.0099678 (identical to `lutt_m3.jsonl`);
  L = 27, 033: E₀ = −4.520795 (NOTES: −4.521). Dimension L = 54, 033: 1 233 486 (NOTES: "1.2M").
* Twist step: at L = 36, φ = 0.1 gives C_s = 0.010005 against 0.009968 at φ = 0.25 (0.4 %), so φ = 0.25 is in the
  quadratic regime.

## L2 (key claim): label mode gapped, so c_total → 1

**Verdict: stands with correction. The conclusion is right and is now much firmer than NOTES says. The
"estimators disagree / N ≤ 6 cannot settle" framing must go: at ρ = 1/6 the label mode is gapped [numerical, four
sizes].**

Label zero modes at fixed density (`zm.py`, `zm2.py`, `analyse.py` → `data/analyse.txt`). Δ_s = E(0, n+1, n−1) +
E(0, n−1, n+1) − 2E(0, n, n). C_s = 2[E(φ₁ = φ, φ₂ = −φ) − E₀]/φ² with φ = 0.25. K_s = π√(C_s/Δ_s), in the ladder_fd
normalization, where two free species give K_s = 1 (the SU(2) point). v_s = L√(Δ_s C_s)/2.

| ρ | L, N | Δ_s/t | L·Δ_s | L·C_s | K_s | v_s |
|---|---|---|---|---|---|---|
| 1/6 | 12, 2 | 0.791 | 9.49 | 1.76 | 1.35 | 2.05 |
| 1/6 | 24, 4 | 0.799 | 19.18 | 0.718 | 0.61 | 1.86 |
| 1/6 | 36, 6 | 0.769 | 27.67 | 0.359 | 0.36 | 1.58 |
| 1/6 | **48, 8** | **0.760** | **36.47** | **0.180** | **0.22** | 1.28 |
| 1/9 | 18, 2 / 36, 4 / **54, 6** | 0.326 / 0.309 / **0.283** | 5.87 / 11.12 / 15.27 | 1.00 / 0.573 / **0.363** | 1.30 / 0.71 / **0.49** | 1.21 / 1.26 / 1.18 |
| 2/9 | 9, 2 / 18, 4 / 27, 6 | 1.485 / 1.372 / 1.171 | 13.4 / 24.7 / 31.6 | 2.91 / 1.35 / 0.74 | 1.47 / 0.73 / 0.48 | |
| 1/12 | 24, 2 / 48, 4 | 0.174 / 0.138 | 4.17 / 6.63 | 0.82 / 0.60 | 1.40 / 0.95 | |
| 1/15 | 30, 2 / 60, 4 | 0.101 / 0.068 | 3.04 / 4.11 | 0.74 / 0.62 | 1.56 / 1.22 | |

L = 48, N = 8 is the new point: (0, 4, 4) has T³ k = 0 dimension 14 120 982 (233M stored off-diagonals), and
(0, 5, 3) has 12 148 600. Both are real and stoquastic at φ = 0. The twisted complex solves were warm-started from
the φ = 0 vector. Each solve took 2–3 min on 4 cores. N = 8 at ρ = 1/9 (L = 72) does not fit in 64-bit masks and was
not run. The charge mode at L = 48 is still gapless-like: L·C_c = 2.00, 1.95, 1.93 at L = 24, 36, 48. So the
collapse of L·C_s is specific to the label mode.

Reading:
* **Gapped, not ∝ 1/L.** At ρ = 1/6, Δ_s(L) = 0.791, 0.799, 0.769, 0.760t over a factor of 4 in L. A gapless mode
  would give Δ_s ∝ 1/L, i.e. 0.20t at L = 48. A 1/L fit through L = 36 and 48 gives Δ_s(∞) ≈ 0.73t, i.e. ≈ 0.37t
  per moved particle. L·C_s halves exactly for every 12 rungs (1.76, 0.72, 0.36, 0.18), so C_s decays
  exponentially with a stiffness length ≈ 12/ln 2 ≈ 17 rungs. ρ = 1/9 and 2/9 behave the same way with three sizes.
* **SU(2)/marginal loophole excluded.** For a spin-gapless Heisenberg-like label sector, the flow is marginally
  irrelevant: K_s → 1 **from above** with 1/ln L corrections, and L·Δ_s, L·C_s are constant up to logs. Here K_s
  crosses 1 between N = 2 and 4 at every ρ ≥ 1/9 and keeps falling: 1.35 → 0.61 → 0.36 → 0.22. Δ_s does not fall
  with L. That is the marginally relevant or relevant side (Luther–Emery type, K_s → 0). Also, nothing in the model
  enforces an SU(2) between residues 1 and 2. The exact symmetries are the U(1) content conservation and the Z₂ of
  reflection, which swaps residues 1 ↔ 2 and Vp ↔ Vm. At balanced content, cos(√8 φ_s) is allowed by symmetry, and
  it is relevant for K_s < 1. So there is no reason for the cosine to be tuned to marginality. Best effective
  description: an Ising-anisotropic (XXZ, Δ_z > 1) label chain in squeezed space, or equivalently a Luther–Emery
  spin gap. It is not an SU(2) chain with a log-marginal cosine.
* **The gap is many-body, not a bound pair** (`twobody.py`, `data/twobody.txt`). At V = −2.2t, E(011) − 2E(010) =
  +0.062, +0.038, +0.029t at L = 24, 48, 60, which is positive and falls like 1/L: no bound 1–2 pair. At V = −2.3t it
  is +0.0087, +0.0064, +0.0055t, i.e. near resonance and still unbound at L = 60. The gap at the largest size falls
  quickly with dilution: 0.76t (ρ = 1/6), 0.28t (1/9), 0.14t (1/12, N = 4), 0.07t (1/15, N = 4). At ρ ≤ 1/12 only
  N ≤ 4 is reachable and K_s ≈ 0.95–1.2, so **a gap is not demonstrated below ρ = 1/9**. There the two-component
  regime extends to longer and longer lengths.
* **Consequences for the "for" estimators in NOTES.** The two-size entanglement growth (c = 1.4–1.9) and the
  "second low k = 1 branch" come from sizes L ≤ 54, which are comparable to the label-stiffness length of about
  17 rungs (≈ 3 interparticle spacings). They are a crossover, not evidence for c = 2. The NOTES' own check that
  v₂ ≠ √(Δ_s C_s) already pointed this way. The Casimir Σcv lying "between" the two readings is the same crossover.

## L1: content landscape and density window

**Verdict: stands for what I could test, with a size qualifier.** My code covers only contents without residue 0.
So the three-residue part was not checked independently. M1 had already checked it up to L = 36.
* L = 54, N = 6: E(033) = −5.489120, E(024) = −5.347778 (NOTES: −5.489 < −5.348). Reproduced.
* L = 27: E(033) = −4.520795 (NOTES −4.521). Charge curvature E(044) + E(022) − 2E(033) = **−0.523t < 0**.
  Reproduced. But at the same ρ = 2/9 with L = 18, N = 4 it is **+0.082t** (small but positive). So the negative
  compressibility at ρ = 2/9 rests on one size, L = 27. ρ = 1/3 was not checked.
* ρ = 1/6: L·Δ_c = 13.3, 15.3, 15.1 at L = 12, 24, 36. L·C_c = 2.35, 2.00, 1.95, 1.93 at L = 12…48. These are positive
  and size independent: a charge liquid, as stated.

## L3: m = 4 label velocity

**Verdict: not checked independently** (m = 4 leg not implemented here). As a statement of method limitation it
is plausible. The inference "label velocity 1/10–1/100 of charge velocity" comes from the width of an N = 4
multiplet. That width is the label bandwidth of four particles, not a measured velocity, so it should be tagged
[heuristic]. The point uses λ_like D₄ (range 5), so it is not NN (ladders_r2 adversary E2). That must stay attached.

## Verdicts and required wording

| Claim | Verdict |
|---|---|
| L1 content landscape / density window (m = 3) | **stands** (033 < 024 at L = 54 and E(L = 27) reproduced; the three-residue part was not re-checked here). Qualifier: negative compressibility at ρ = 2/9 is a single size (L = 27); at L = 18 it is +0.08t. |
| L2 c_total ≤ 2, label mode gapped → c_total = 1 | **stands with correction (stronger)**: settled at ρ = 1/6 (four sizes, N = 2…8) and supported at ρ = 1/9, 2/9 (three sizes). The "estimators disagree / cannot settle" wording and the entanglement 1.4–1.9 as evidence "for" c = 2 must be demoted to a finite-size crossover. Not demonstrated for ρ ≤ 1/12. |
| L3 m = 4 label too slow for ED c | **not yet checkable** here. The velocity ratio is [heuristic] from a multiplet width, at a non-NN (range-5) point. |

Required wording for NOTES Summary item 2 (replacing "between 1 and 2 … estimators disagree"):

> **m = 3 total c = 1 at ρ ≥ 1/9 [numerical]: the two-residue label mode is gapped.** At ρ = 1/6 the label gap
> Δ_s = E(0,n+1,n−1) + E(0,n−1,n+1) − 2E(0,n,n) is 0.79, 0.80, 0.77, 0.76t at L = 12, 24, 36, 48 (N = 2…8). It does
> not scale as 1/L. Extrapolated, it is ≈ 0.73t, i.e. ≈ 0.37t per moved particle. The label twist stiffness L·C_s
> halves every 12 rungs (1.76 → 0.18), and K_s falls through 1 to 0.22. The charge mode is size independent.
> ρ = 1/9 (L = 18–54) and 2/9 (L = 9–27) behave the same way. This is a relevant (Luther–Emery / Ising-like)
> label cosine, not a marginal SU(2) one, since K_s < 1 and falling. Entanglement growth (1.4–1.9) and the second
> k = 1 branch at L ≤ 54 are a crossover on the label length scale (~17 rungs). The gap shrinks with dilution
> (0.14t at ρ = 1/12, N = 4). Below ρ = 1/9 the sizes reachable here (N ≤ 4) do not settle it. Upper bound
> c_total ≤ 2 (two residues). Leading-order effective model only; literal ladder needs r ≲ 0.01 (ladders_r2 M1).

## Files

`legs.py` (leg enumeration, dimension counts), `ladk.py` (k = 0 ED with species twist), `check_build.py`,
`zm.py` (small sizes: E₀, label move, twists, charge N ± 2), `zm2.py` (large sizes, one build per sector, warm-started
twisted Lanczos), `twobody.py`, `analyse.py`. Data: `data/zm.jsonl` (all zero-mode records), `data/analyse.txt`,
`data/twobody.txt`, `data/check_build.txt`, logs `data/zm_L48_N8.log`, `data/zm_L54_N6.log`.
