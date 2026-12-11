# nscaling: do the chiral d = 8 members stay gapless as n grows?

2026-12-11. Claude Opus 5.5 (agent "nscaling" of the d8_chiral_stability team) for Sal Pace. **Status: complete for
this round; attacked by the team adversary ([adversary/ATTACK.md](../adversary/ATTACK.md)): claims 3, 9 and 10 corrected; no human review.** Tags as in CONTRIBUTING plus the team's
[exact] (exact given stated inputs), [numerical] (floating point / mpmath), [heuristic RG] (one-loop patch RG of
[d8_fragility rg](../../d8_fragility_20261211/rg/README.md), imported unchanged), [heuristic] (modelling step),
[extrapolation].

## Members studied (exact parameters)

The [d8_arbitrary_chirality](../../d8_arbitrary_chirality_20261207/README.md) audit rails: a = 4, w = 1/2, unit
termination V = 1, **D = 4^(n+4)**, transfer T from `audit_intervals.physical_transfer` (Arb, 1024+160n bits, midpoints),
**u = 10^(-e) |T00|, χ = β u with β = π/3** (also β = 101/100 for n ≤ 6). Symbol in units t¹²|T00|:
h(k) = e^{ik}T + e^{-ik}Tᵀ + uI + iχJ. Check: n = 11, e = 41, β = 1 reproduces the certified 18 points,
v_min = 1.4598e-41 and chord 1.15224e-4 to all printed digits [numerical].

For every n I scanned e (`scan_e.py`; n = 2–8 all integers e ≤ 4.5n+9, n = 10–14 windows near the plateau) and kept
two members per n: **A** = largest F seen, best margin among those; **B** = first e of the small-u plateau (the
regime the theorem's "sufficiently small u" refers to). `select_members.py` → `data/members.json`.

## Claims

| # | claim | tag |
|---|---|---|
| 1 | F(e) is a staircase, not monotone: new Fermi pairs appear on ever-deeper hierarchical levels as u decreases, some disappear again; the small-u plateau F can be below the maximum (n = 4: max 3, plateau 2; n = 8: max 6, plateau 4). π/3 and 101/100 give the same staircase and margins within a few %. | [numerical] |
| 2 | All Fermi points sit on the last orbital (weight ≥ 0.999 except at fresh crossings, e.g. n = 5, e = 11 mixes orbitals 3, 4). v_min ≈ 10^{-4(n-1)} \|T00\| on the plateau. | [numerical] |
| 3 | On the plateau **q_min ∝ u at fixed β** (exactly ×1/10 per decade of u). In β, q_min is affine, u\|a − bβ\|, and it is ∝ χ only when the minimal channel is a partner (k ↔ −k) Cooper channel (n = 2, 4, 6, 8 e = 28). At n = 3 (e = 9, 10), n = 5 (e = 18), and per table 1 also at n = 10 (e = 38) and 12, the minimal channel is **non-partner**: it has a non-chiral part ∝ u, which the chiral part partially cancels. **Exceptional slopes exist** at which such a channel is exactly resonant: n = 3, L0R4←L1R3 at β\* ≈ 1.4422 for every small u; n = 5 near β ≈ 1.27. So q_min/u measures the distance of β from the nearest exceptional slope. (corrected after adversary, see [adversary/ATTACK.md](../adversary/ATTACK.md)) | [numerical] [checked] |
| 4 | For tuned members q_min(n) stays in 1e-5 … 2e-2 up to n = 14 (table 1), with no exponential trend; ln(Λ/q_min) ≤ 10.8 for every member with a flow. The theorem's separation is positive for each member but **not uniform**: for fixed β and u → 0 it vanishes linearly in u, and no n-uniform lower bound follows from the proof. q_min is controlled by the distance of β from the exceptional slopes, whose number grows with the process count (≈F⁴), not directly by F⁴ random sums (corrected after adversary, see [adversary/ATTACK.md](../adversary/ATTACK.md)). | [numerical] / [read] |
| 5 | No exact non-forward quartic or sextic resonance in any listed member (β = π/3, 101/100; independently reproduced for n = 2 e = 6, n = 3 e = 9, 10, n = 4 e = 14, n = 5 e = 18). This holds for the listed slopes, not for every chiral slope (claim 3) (corrected after adversary, see [adversary/ATTACK.md](../adversary/ATTACK.md)) (smallest sextic 6.6e-6 at n = 10, e = 38; sextics have free dimension 3, irrelevant at weak coupling). | [numerical] |
| 6 | The one-loop critical dimensionless coupling is **λ_c ≈ 0.05–0.3** when near-resonances are present and ≈ 0.3–1 (forward-limited) when q_min ≳ 2e-3, for the actual vertex, NN density of both signs and random orbital-resolved sets, **at every n up to 14 with no systematic degradation in n** (table 2; smallest 0.03 at n = 10, e = 38, where ln(Λ/q) = 10.8, consistent with λ_c ~ s*/ℓ_q). The flow is always cut at ℓ ≤ 12; nothing accumulates. (The n = 11, F = 9 member's flow, P = 18, did not finish in the time budget.) | [heuristic RG] |
| 7 | **Actual vertices for the chiral rails** (t¹⁴ junction, `extract_chiral.py`, vertices/ code unchanged): n = 2, 3 exact, n = 4, 5 Arb 1024 bits (radius ≤ 3e-334). Their projected vertex on the Fermi points is reproduced to ≤ 1.1 % by the **single tier-0 monomial c01 n_{R0} n_{R1}** (`tier0_check.py`), although the Fermi weight on orbitals 0, 1 is only 1e-16 … 1e-3: c01/\|T00\| = −6.3e7, −6.8e16, −1.9e28, −1.3e42 (n = 2…5) overwhelms the weights. Cross-junction terms give C < 1. | [exact] / [numerical] |
| 8 | In absolute units c01 falls by exactly 4^-7 per bit (ratios 6.166e-5, 6.119e-5, 6.107e-5 → 4^-7 = 6.104e-5), i.e. c01_abs ∝ D^-7, while \|T00\| ∝ D^-2(n+2)·…; hence **c01/\|T00\| ≈ 10^{1.2 n² + …}** (super-exponential; for fixed D it would be exponential, ×D² per bit). Used for n > 5. | [exact] n ≤ 5, [extrapolation] n > 5 |
| 9 | **Corrected after adversary, see [adversary/ATTACK.md](../adversary/ATTACK.md).** For n ≥ 3 the "t_c estimate" below equals in every row the deep-orbital perturbativity bound t_pert = √(0.1/(0.851\|c01\|)). That is a validity bound of the leading-band one-loop input, **not a critical coupling**, and 10^{−0.6n²} is just \|c01(n)\|^{−1/2}. No critical coupling is determined for n ≥ 3. The heuristic flow with the induced vertex finds no instability below t_pert (its own t_c exceeds t_pert by 1.4× at n = 3 and 5e9× at n = 14). Only at n = 2 is the estimate a flow result. χ00(π) is 0.90 on these rails (adversary, independent; 0.851 is the n = 2 COEFFICIENT value), which is a 3 % effect. Orbital-1 perturbativity (χ11(π) ≈ 1.1e4) was not imposed and could lower the window ≈ 11× in t. Original text: for each fixed n there is a positive one-loop t_c(n) (table 2): first order 1e-4 (n = 2), 1.3e-7 (3), 1.5e-10 (4), 1.4e-15 (5), 1.6e-21 (6), 1e-37 (8), 2e-59 (10), 3e-117 (14). Including the induced second-order vertex (orbital-0 fluctuations, calibrated on the n = 2 COEFFICIENT result 5.02e14 t⁴) and the requirement that t²·c01 stay perturbative for the deep orbitals (2·½|c01|t²χ00(π) < 0.1), the estimate is **t_c(n) ≈ 1.5e-5, 1.3e-9, 2.5e-15, 3.0e-22, 2.2e-30, 3e-50, 6e-75, 4e-89, 2e-104, 1e-138 for n = 2, 3, 4, 5, 6, 8, 10, 11, 12, 14**, fit log10 t_c ≈ −0.6 n² − 1.5 n + 1.0. | [heuristic RG] + [heuristic] + [extrapolation] |
| 10 | For β = π/3, D = 4^(n+4) and n ≤ 14, the one-loop analysis finds nothing that kills the listed chiral members for **t < t_pert(n)**: no exact resonance appears at these slopes, λ_c shows no n-trend, and sextics are irrelevant. **What shrinks like 10^{-0.6 n²} is the window in which this analysis is controlled** (deep-orbital non-perturbativity of the giant tier-0 term), not a critical coupling. Above t_pert nothing is known in either direction. The statement is slope-specific (exceptional slopes, claim 3) and D-specific. λ_c is a one-loop number that the toy calibration finds optimistic, and HF for n ≥ 4 is not done (corrected after adversary, see [adversary/ATTACK.md](../adversary/ATTACK.md)). | [heuristic RG] |

Validation: `rg_n.py` on the n = 2 COEFFICIENT member (fermi/model from d8_fragility) gives C = 5.994e4, λ_c = 0.0747,
t_c = 1.117e-3, reproducing rg/README and chiral_numerics; the tc_model induced formula then gives 1.10e-4 against
chiral_numerics' flow value 1.13e-4.

## Table 1. Free Fermi data and processes (β = π/3; v in \|T00\| per unit cell momentum) [numerical]

Process counts are distinct non-forward quartics {a<b} ← {c<d} and disjoint-triple sextics; mismatches at 70 digits
from 50-digit momenta. Λ = min(½ min separation, 0.1).

| n | e | F | v_min | v_max | q4_min (process) | #q4 < 1e-3 / 1e-4 | q6_min | #q6 < 1e-3 | ln(Λ/q4_min) |
|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|
| 2 | 4 | 2 | 8.1e-05 | 5.5e-04 | 1.94e-02 (L0R3<-L1R2) | 0 / 0 | – | 0 | 1.6 |
| 2 | 6 | 2 | 3.0e-04 | 3.1e-04 | 2.05e-04 (L0R3<-L1R2) | 1 / 0 | – | 0 | 6.2 |
| 3 | 9 | 3 | 3.2e-08 | 4.2e-08 | 5.79e-04 (L0R4<-L1R3) | 3 / 0 | 7.6e-01 | 0 | 5.2 |
| 3 | 10 | 3 | 3.7e-08 | 3.8e-08 | 2.80e-05 (L0R4<-L1R3) | 5 / 3 | 8.1e-01 | 0 | 8.2 |
| 4 | 12 | 3 | 3.8e-12 | 1.2e-11 | 2.66e-03 (L0R5<-L1R4) | 0 / 0 | 3.4e-01 | 0 | 3.6 |
| 4 | 13 | 3 | 1.7e-12 | 4.9e-12 | 6.77e-05 (L0R5<-L1R4) | 3 / 1 | 6.1e-02 | 0 | – |
| 4 | 14 | 2 | 4.7e-12 | 4.7e-12 | 9.70e-05 (L0R3<-L1R2) | 1 / 1 | – | 0 | 7.0 |
| 5 | 11 | 3 | 1.6e-12 | 5.8e-12 | 2.17e-02 (L1R4<-L2R3) | 0 / 0 | 3.2e-01 | 0 | 1.6 |
| 5 | 18 | 3 | 5.5e-16 | 5.6e-16 | 1.19e-05 (L1R5<-L2R4) | 5 / 3 | 2.0e-01 | 0 | 9.1 |
| 6 | 20 | 4 | 9.6e-21 | 1.7e-19 | 3.49e-04 (L0R7<-L1R6) | 1 / 0 | 1.1e-02 | 0 | 5.7 |
| 6 | 21 | 4 | 5.4e-20 | 6.9e-20 | 2.10e-04 (L0R7<-L1R6) | 7 / 0 | 1.7e-02 | 0 | 6.2 |
| 8 | 28 | 6 | 5.0e-28 | 2.0e-27 | 4.80e-05 (L1R10<-L3R8) | 4 / 2 | 7.1e-04 | 2 | 7.5 |
| 8 | 30 | 4 | 7.7e-28 | 7.8e-28 | 9.58e-06 (L0R5<-L1R4) | 12 / 12 | 4.6e-03 | 0 | 9.3 |
| 10 | 29 | 6 | 2.2e-30 | 1.0e-29 | 3.99e-03 (L4R7<-L5R6) | 0 / 0 | 6.5e-04 | 1 | 3.5 |
| 10 | 38 | 6 | 7.5e-36 | 9.2e-36 | 2.21e-06 (L1R9<-L3R7) | 33 / 21 | 6.6e-06 | 54 | 10.8 |
| 11 | 36 | 6 | 3.1e-36 | 4.8e-36 | 4.22e-04 (L0R11<-L1R10) | 3 / 0 | 8.1e-05 | 18 | 5.5 |
| 11 | 41 | 9 | 1.5e-41 | 1.1e-39 | 1.21e-04 (L1R16<-L2R15) | 26 / 0 | 1.5e-05 | 70 | – |
| 12 | 40 | 7 | 2.1e-41 | 5.2e-40 | 3.75e-04 (L0L1<-L5R11) | 4 / 0 | 4.5e-04 | 6 | 5.6 |
| 14 | 47 | 7 | 1.2e-48 | 1.9e-47 | 4.47e-04 (L4R9<-L5R8) | 2 / 0 | 1.5e-04 | 16 | 5.5 |

## Table 2. One-loop critical couplings and t_c(n) [heuristic RG]

(Corrected after adversary, see [adversary/ATTACK.md](../adversary/ATTACK.md).) For n ≥ 3 the last column is t_pert, a validity bound, not a critical coupling.

C1 = max dimensionless projected tier-0 vertex per t² (= actual H4 within 1 % for n ≤ 5; * = c01 extrapolated by 4^-7 per
bit). λ_c: largest unit-direction coupling with no active vertex reaching 1 before the last switch-off ℓ = ln(Λ/q)+1.
t_c first order = √(λ_c/C1). With induced: solve C1 t² + C2 t⁴ = λ_c, C2 = κ c01² (projection of NN orbital-1 density),
κ = 0.170 fixed by the n = 2 COEFFICIENT member. t_pert = √(0.1/(0.851 |c01|)). Estimate = min.

| n | e | F | c01/abs(T00) | C1 per t² | λ_c (tier-0) | λ_c generic (V1>0, V1<0, rnd0, rnd1) | t_c first order | t_c with induced | t_pert | t_c estimate |
|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|
| 2 | 4 | 2 | -6.3e+07 | 1.2e+07 | 0.679 | 0.78, 1.00, 1.00, 1.00 | 2.4e-04 | 2.5e-05 | 4.3e-05 | 2.5e-05 |
| 2 | 6 | 2 | -6.3e+07 | 7.3e+06 | 0.075 | 0.15, 0.80, 0.80, 0.80 | 1.0e-04 | 1.5e-05 | 4.3e-05 | 1.5e-05 |
| 3 | 9 | 3 | -6.8e+16 | 4.7e+12 | 0.117 | 0.14, 0.29, 0.14, 0.14 | 1.6e-07 | 2.0e-09 | 1.3e-09 | 1.3e-09 |
| 3 | 10 | 3 | -6.8e+16 | 4.3e+12 | 0.071 | 0.08, 0.18, 0.08, 0.08 | 1.3e-07 | 1.8e-09 | 1.3e-09 | 1.3e-09 |
| 4 | 12 | 3 | -1.9e+28 | 7.9e+20 | 0.576 | 0.29, 0.35, 0.35, 0.29 | 2.7e-11 | 4.6e-14 | 2.5e-15 | 2.5e-15 |
| 4 | 14 | 2 | -1.9e+28 | 3.1e+18 | 0.070 | 0.11, 0.15, 0.15, 0.11 | 1.5e-10 | 4.1e-14 | 2.5e-15 | 2.5e-15 |
| 5 | 11 | 3 | -1.3e+42 | 2.6e+34 | 0.899 | 0.83, 0.91, 0.91, 0.91 | 5.9e-18 | 7.3e-21 | 3.0e-22 | 3.0e-22 |
| 5 | 18 | 3 | -1.3e+42 | 3.7e+28 | 0.068 | 0.07, 0.13, 0.07, 0.13 | 1.4e-15 | 3.2e-20 | 3.0e-22 | 3.0e-22 |
| 6 | 20 | 4 | -2.4e+58* | 1.1e+43 | 0.478 | 0.47, 0.28, 0.47, 0.28 | 2.1e-22 | 2.6e-27 | 2.2e-30 | 2.2e-30 |
| 6 | 21 | 4 | -2.4e+58* | 4.7e+40 | 0.115 | 0.08, 0.14, 0.08, 0.14 | 1.6e-21 | 1.9e-27 | 2.2e-30 | 2.2e-30 |
| 8 | 28 | 6 | -1.3e+98* | 1.8e+76 | 0.296 | 0.27, 0.18, 0.27, 0.18 | 4.1e-39 | 1.9e-45 | 3.0e-50 | 3.0e-50 |
| 8 | 30 | 4 | -1.3e+98* | 6.0e+72 | 0.062 | 0.05, 0.07, 0.05, 0.07 | 1.0e-37 | 1.9e-45 | 3.0e-50 | 3.0e-50 |
| 10 | 29 | 6 | -3.0e+147* | 2.2e+123 | 1.000 | 0.45, 0.49, 0.49, 0.49 | 2.1e-62 | 2.0e-69 | 6.3e-75 | 6.3e-75 |
| 10 | 38 | 6 | -3.0e+147* | 1.3e+116 | 0.063 | 0.03, 0.06, 0.06, 0.06 | 2.2e-59 | 2.5e-68 | 6.3e-75 | 6.3e-75 |
| 11 | 36 | 6 | -5.9e+175* | 1.3e+144 | 0.177 | 0.08, 0.12, 0.12, 0.08 | 3.6e-73 | 2.8e-82 | 4.4e-89 | 4.4e-89 |
| 12 | 40 | 7 | -3.0e+206* | 2.8e+172 | 1.000 | 0.46, 0.62, 0.46, 0.62 | 6.0e-87 | 1.3e-96 | 2.0e-104 | 2.0e-104 |
| 14 | 47 | 7 | -1.3e+275* | 4.2e+232 | 0.423 | 0.21, 0.17, 0.17, 0.17 | 3.2e-117 | 5.2e-129 | 9.5e-139 | 9.5e-139 |

## Main objections / caveats

* **D = 4^(n+4)** is the audit's choice; the theorem only needs "D large enough". The super-exponential law comes from
  c01/|T00| ∝ D^(2n−3); at fixed D (e.g. D = 4096, walk-1/8 family: ×1.7e7 per bit) the same mechanism gives
  t_c ~ exponential in n. Whether small D keeps the chiral F_n is untested here.
* t_pert uses the n = 2 orbital-0 susceptibility χ00(π) = 0.851 (the top-left block of T/|T00| is n-independent:
  T00 = 1, T11 = 2.27e-4, T22 = 5.2e-8, … for every n). Violating it does not prove a gap; it means the leading-band
  Fermi data are no longer the right input. The induced vertex is a NN proxy calibrated on one number.
* One loop, linearised patches, no Hartree–Fock shift of the Fermi points. At n = 2 the HF margin (|δk| < q/4) was
  2.7× more restrictive than the flow (chiral_numerics); I did not redo HF for n ≥ 3.
* t¹⁵ and higher payload-dependent terms are not included (as in chiral_numerics §4).
* n = 10–14 use windows of e only; F there is a lower bound for max F. n = 12, 14 scans stopped early.

## Files and reproduction (from this folder, `OMP_NUM_THREADS=1`; python-flint 0.9.0, mpmath, numpy)

| script | what | runtime (shared 4-core box) |
|---|---|---|
| `chiral_members.py` | rails, Fermi data (mpmath, dps = 80+3n²+1.2ne) | 0.01 s (n = 2) … 30 s (n = 11) … 45 s (n = 14) per member |
| `scan_e.py n beta e1,e2,..` | F, v, chords vs e → `data/scan_*.json`, `logs/scan_*.log` | n ≤ 6: < 1 min; n = 8: 2 min; n = 10–14: 10–20 min per window |
| `select_members.py` | members A/B → `data/members.json` | s |
| `processes.py n:e ...` | Fermi JSON + quartic/sextic lists → `data/fermi_*.json`, `data/proc_*.json` | s … 1 min |
| `extract_chiral.py n [--prec=1024]` | t¹⁴ junction for the rails → `data/model_chiralrail_n*.json` | 0.6 s, 6 s, 24 s, 290 s (n = 2…5) |
| `rg_n.py FERMI MODEL NRAND` | full actual-H4 and generic flows → `data/rg_*.json` | 5–10 s per member (n ≤ 4) |
| `tiers.py`, `tier0_check.py` | vertex by tier; tier-0 monomial check → `data/tier0_check.json` | s |
| `tc_model.py n:e ...` | table 2 → `data/tc_*.json` | 5 s (n = 2) … minutes (n ≥ 10) per member |
| `summary.py` | tables → `data/summary.json` | s |
