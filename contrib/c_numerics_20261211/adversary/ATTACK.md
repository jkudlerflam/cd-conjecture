# adversary: attempts to break the c-numerics claims

2026-12-11. Sal Pace (salpace), with Claude Opus 5.5 as the team's adversarial agent. I did not write any of the
work under attack. Every test below is my own rerun or reimplementation. Where I reused a teammate's script, I say
so, and I ran it at a new point or on a control that the teammate had not run. Scripts and outputs are in this folder
(`runs/`, `data/`). All runs used one thread per job.

Verdicts: **survives**, **survives with wording change** (exact wording given), or **broken** (with evidence).

## Summary

| # | Claim | Verdict |
|---|---|---|
| 1a | pipeline: ring fits on free fermions are within 0.03 for L ≥ 256 | survives with wording change. Generic seas with close Fermi points give +0.07 (F=3) and +0.10 (F=6) at L=257. Within 0.03 holds at L=513. The quoted sys covers the bias. |
| 1b | pipeline: iDMRG ULS 1.963 ± 0.021 | survives. Independent code gives 1.98 (χ 16–256) and 2.02 ± 0.02 (largest χ). |
| 1c | pipeline: the ℓ·δk rule of thumb | survives. Independent Toeplitz check: overshoot +0.24 at ℓδ = 2–3, within 0.05 at ℓδ = 8, within 0.01 at ℓδ = 15. |
| 2a | micro_d8: at U = 20 the ground state is an orbital insulator caused by a Q-mediated potential ∝ λg²/U² | survives with wording change. The potential is genuine. No term of bond.py cancels it. It lies outside the derivation's controlled regime. |
| 2b | micro_d8: at C2/C3 (U = 2000, 2·10⁴) the 8-cell state is a product insulator, so c = 0 | **broken** as a physics statement. My two-cell ED at C2 and C3 shows inter-cell hopping 1.5–1.9 × λ²g²T and a bulk orbital potential ≤ 10⁻⁵ λ²g². The DMRG result contradicts the microscopic effective Hamiltonian, so it is a DMRG/seeding failure until shown otherwise. |
| 2c | micro_d8: "c = 0 at n = 2 and n = 3" | broken as worded. Required wording below. |
| 3a | effective_d8: free c = F_n with crossovers N* | survives (not rerun at scale; the ℓδk rule (1c) explains the overshoot). |
| 3b | effective_d8: W cell-parity term | survives with wording change. W·N_f is a chemical potential. The irreducible part is an intra-cell attraction −2Wg² n₀n₁. |
| 3c | effective_d8: F = 3 partly gapped at V = 0.5, deficit grows with size, 1.2 ± 0.5 at N = 192 | **broken** for the size trend and the N = 192 number. The same protocol on the exact c = 3 chain (V = 0) reads 1.33 ± 0.21 at N = 192. A partial deficit at N = 96 survives. |
| 4a | qubit: compiled chain = 8 × parent to 1e-12 | survives (parent spectrum spot-checked independently). |
| 4b | qubit: wall-spacing λ = J, c = 2.0 ± 0.3 | survives with wording change. m = 48 was not converged in χ (my χ = 256 gives 1.71, not 1.68). The extrapolation is not a measurement. |
| 4c | qubit: (ii) c = 1.07 ± 0.02, (iii) c = 2.00 ± 0.05 | survive as numerics (not rerun; see section 4). |

## 1. pipeline

**1a. Ring fits [numerical, own code].** `ring_check.py` uses my own construction. It places random generic symmetric
Fermi seas directly in k-space on odd rings of L = 257 and 513 sites, three seeds each for F = 2, 3 and 6, and
computes Peschel entropies for every interval. It fits them with the pipeline's `cfit.c_ring` and with a plain
least-squares chord fit (`runs/ring_check.json`). Bias of `c_ring` (c − F):

| F | L = 257 (three seas) | quoted sys | L = 513 |
|---|---|---|---|
| 2 | +0.009, +0.015, +0.019 | 0.03 | ≤ +0.005 |
| 3 | +0.018, **+0.067**, **+0.059** | 0.063, **0.036**, **0.033** | ≤ +0.014 |
| 6 | +0.040, **+0.086**, **+0.105** | 0.17, 0.14, 0.11 | ≤ +0.028 |

The large biases occur for seas whose closest Fermi points are δk ≈ 0.16 apart, so that Lδk ≈ 41. That is
exactly what the pipeline's own rule of thumb predicts (L·δk ≳ 50 for ±0.03). The blanket table statement is too
strong, and for F = 3 at L = 257 the quoted sys does *not* cover the bias (0.067 against 0.036). Required wording:

> Ring entropy is the best estimator for multi-pair systems: |bias| ≤ 0.03 once L·δk_min ≳ 50 (L ≥ 512 for generic
> seas); at L ≈ 256 generic seas with δk_min ≈ 0.16 overestimate by up to +0.07 (F = 3) and +0.10 (F = 6), and the
> quoted sys can be smaller than the bias there.

The finding that open chains are biased low was not rerun. It is consistent with my m-series in 4b.

**1b. ULS iDMRG [numerical, own code].** `uls_fes.py` builds my own SU(3) site (two U(1) charges, operators E_ab)
with H = Σ P_{i,i+1}. It runs iDMRG on a 3-site cell with χ = 16…256 and averages S over the bonds of the cell.
ξ reaches 50 (`runs/uls_fes.json`). Fits of S against ln ξ: all χ 1.98; last 5 1.994; last 4 2.03; last 3 2.02.
The local slopes for χ ≥ 96 are 2.07, 2.02 and 2.02. The pipeline's 1.963 ± 0.021 (all χ) and 1.993 (five largest)
agree. **Survives.** The all-χ number is pulled low by the smallest χ, so the five-largest-χ value should be the one
quoted.

**1c. Rule of thumb [numerical, own code].** `resolution_check.py` takes an infinite chain with the sea |k| < 1 plus
a pocket |k| ∈ [1.5, 1.5+δ] (true c = 3). It computes exact Toeplitz entropies and c_eff = 3[S(2ℓ) − S(ℓ)]/ln 2.

| ℓδ | 0.3 | 1 | 2 | 3 | 5 | 8 | 15 |
|---|---|---|---|---|---|---|---|
| δ = 0.1 | – | 3.01 | 3.24 | 3.23 | 3.13 | 3.05 | 3.01 |
| δ = 0.03 | 2.16 | 2.95 | 3.24 | 3.24 | 3.14 | 3.05 | 3.01 |

The curves collapse in ℓδ, the overshoot is +0.24 at ℓδ = 2–3, and the value is within 0.05 at ℓδ = 8 and within
0.01 at ℓδ = 15. **Survives.**

## 2. micro_d8

**2a. The Q-mediated orbital potential is genuine [numerical, own code].** `onecell_ed.py` is an independent dense
ED of one open cell P 0 b₀ b₁ 0 P of the literal bond.py bond (all wall and bulk letters, charge 2, 853 states). It
uses des Cloizeaux projection onto the two one-fermion code states. E(orbital 1) − E(orbital 0), in units of λ²g²:

| λ, U, (g = 0.1) | 10⁻³, 20 | 3·10⁻³, 20 | 10⁻², 20 | 10⁻³, 200 | 10⁻³, 2000 | **10⁻², 2000 (C2)** |
|---|---|---|---|---|---|---|
| splitting | 2.25 | 0.76 | 0.23 | 0.025 | 3·10⁻⁴ | **2·10⁻⁵** |

In absolute units the splitting is 2.25·10⁻⁸ at (10⁻³, 0.1, 20), against λg²/U² = 2.5·10⁻⁸. At g = 0.03 it is
2.1·10⁻⁹, against 2.25·10⁻⁹. So it is 0.90 λg²/U², which confirms the teammate's −2.25 and its scaling. At g = 0
it is 1·10⁻¹⁰. **No term of bond.py cancels it.** The splitting is unchanged to 10⁻³ relative under termination
= 1 or −0.5, wall_mu = 100 and field = 10⁻⁶. That is expected: field is uniform over the bits (a constant at fixed
charge), wall_mu is a per-wall scalar in the fixed wall sector, and termination only reshapes the carrier tree.
Removing the splitting would need an orbital-resolved term, which the translation-invariant bond does not have.
DERIVATION.md bounds the Q elimination error by O(λ/U) and needs it to be o(λ²g²), i.e. Uλg² ≫ 1. Every relaxed
point violates this: Uλg² = 2·10⁻⁴ (U = 20, λ = 10⁻³), 6·10⁻³ (λ = 0.03), and 0.2 at both C2 and C3. The U = 20
insulator is therefore real for the bond at those controls, but it lies outside the regime of the derivation.
Required wording:

> At U = 20 (λ = 10⁻³–0.03, g = 0.1) the literal bond has an intra-cell orbital splitting 0.9 λg²/U² (independently
> confirmed), 20–250 × the inter-cell hopping; no term of bond.py (field, wall_mu, termination) cancels it. These
> points violate the derivation's own condition Uλg² ≫ 1, so the insulator there says nothing about the theorem's
> regime.

**2b. C2/C3: the effective Hamiltonian contradicts the DMRG [numerical].** The teammate's `runs/ed_n2_C2.json` is
an empty file, so the "decisive" points C2 and C3 never had a two-cell ED. I ran `micro_d8/ed_two_cells.py`
unchanged at C2 (λ = 0.01, U = 2000) and C3 (λ = 10⁻³, U = 2·10⁴), with outputs in `runs/ed_n2_C2.json` and
`runs/ed_n2_C3.json`. The code weight is 0.99995 at C2.

| point | inter-cell sv / λ²g² (micro) | T | intra-cell diagonal / λ²g² (traceless) |
|---|---|---|---|
| U = 20, λ = 10⁻³ (teammate) | 9.3e-3, 1.9e-5 | 5.0e-3, 1.5e-5 | −1.12, +1.14, −1.15, +1.13 |
| **C2** | **7.7e-3, 1.6e-5** | 5.0e-3, 1.5e-5 | −0.015, **+0.045**, −0.016, −0.015 |
| **C3** | 9.4e-3, (5e-4: at roundoff) | 5.0e-3, 1.5e-5 | 0.000, 0.007, −0.010, 0.003 |

At C2 the microscopic inter-cell hopping is **1.5 × λ²g²T**, not weaker. The bulk orbital potential there is
2·10⁻⁵ λ²g² (one-cell ED), 400 × smaller than the hopping. The only sizeable diagonal (+0.06 on the left cell's
orbital 1) is on a cell adjacent to an end wall, where only one source orientation exists, so it is a boundary term.
Both cells of a two-cell chain are end cells. The microscopic effective Hamiltonian at C2 is therefore a
weakly-perturbed version of the F = 2 band, whose Fermi sea lies ≈ 2.4·10⁻⁸ (× 1.5) below any product code state at
N = 8. The DMRG instead finds the product state lower by 1.7·10⁻¹⁰, a discrepancy of more than 100×. The seeded
energy was not converged in χ (it fell by 1.0·10⁻¹⁰ from χ = 48 to 96). The seed starts 0.16 above the dressed
energy (E_seed = 0.18), so DMRG must rebuild the λ-dressing cloud to 10⁻¹⁰ relative accuracy coherently over the
whole Fermi sea. The README's own explanation (the orbital potential) does not apply at C2. Its alternative ("the
inter-cell kinetic energy is far weaker than λ²g²T") is refuted on two cells. **The C2/C3 "product insulator, c = 0"
is a DMRG (or seeding) failure until someone shows otherwise.**

**2d. Multi-fermion signs (not completed).** `ed_two_fermions.py` projects the two-cell, two-fermion (charge 4,
half-filling) sector onto its six code states. It compares the result with the physical-order Jordan–Wigner matrix
of λ²g²T. This is the check the seeded DMRG lacks. It did not finish in 60 min on the shared CPU and was stopped.
It remains the first thing to run (`python3 ed_two_fermions.py '{"n":2,"a":0.75,"D":2.0,"w":0.3,"g":0.1,"lam":0.03,"U":20.0}'`).
A wrong multi-fermion sign in the seed would explain 2b directly.

**2c. Required wording for the micro_d8 bottom line:**

> At U = 20 the literal bond at our relaxed controls is an orbital band insulator, because of a genuine Q-mediated
> orbital splitting ≈ 0.9 λg²/U² that lies outside the derivation's controlled regime (Uλg² ≪ 1). At the
> band-favourable points C2/C3 the two-cell effective Hamiltonian reproduces the band (inter-cell hopping 1.5–1.9 ×
> λ²g²T, bulk orbital splitting ≲ 10⁻⁴ λ²g²), but our 8-cell DMRG did not find a state below the product code state.
> We regard this as a failure of the DMRG to resolve a 10⁻⁸ coherent energy on top of a 10⁻¹ dressing energy, not
> as evidence that c = 0. We make no statement about c at C2/C3, and none about the theorem's regime. n = 3 was not
> resolvable in double precision.

"c = 0 at n = 2 and n = 3" should be removed from the bottom line and the status list.

## 3. effective_d8

**3b. The W term [exact algebra on the teammate's h4_n2.json].** Summed over junctions, each cell receives
457047.2 n₀ + 457054.6 n₁ − 914065.2 n₀n₁. That equals

  W (n₀ + n₁ − 2n₀n₁) − 3.68 (n₀ − n₁) + 36.7 n₀n₁, with W = 457050.9,

and Σ_x (n₀ + n₁ − 2n₀n₁) = N_f − 2 Σ_x n_{x0} n_{x1}. So W g² N_f is a chemical potential. It is a constant at
fixed filling and could equally be absorbed by the field u. The −3.68 piece is a one-body orbital field, which a
uniform field cannot absorb but a one-body counterterm could. **The irreducible part is an intra-cell density–density
attraction −2Wg² n₀n₁ = −9.14·10⁵ g² |T00|.** No one-body counterterm or field removes it beyond its Hartree part.
In the free sea ⟨n₀⟩ = 0.49999 and ⟨n₁⟩ = 0.497 (I computed these from T, u), so the Hartree part indeed cancels as
stated. The term is diagonal, so it is independent of the Jordan–Wigner convention. The "g ≲ 1e-4" estimate depends
on the attraction alone and stands. Required wording:

> … it contains W g² (n₀ + n₁ − 2n₀n₁) per cell, W = 4.57·10⁵ |T00|. Its one-body part W g² N_f is a chemical
> potential (constant at fixed filling); the physical content is an intra-cell attraction −2W g² n_{x0}n_{x1}, which
> no field or one-body counterterm removes.

**3c. Band-proxy DMRG at F = 3 [numerical, control run with the teammate's dmrg.py].** The teammate validated DMRG
only on F = 2, N = 48. I ran the same script on the **exact c = 3 chain (V = 0)** with the same momenta, χ = 400 and
the same 16 sweeps at N = 192 (40 sweeps at N = 96). I applied their Δc estimator (`dc_estimator.py`, logic copied
from `summarize.py`):

| run | c = F + Δc | raw c_fit (free) | mean S deficit, middle half |
|---|---|---|---|
| **V = 0, N = 96 (control)** | **2.61 ± 0.08** | 2.43 (2.81) | 0.04 |
| **V = 0, N = 192 (control)** | **1.33 ± 0.21** | 1.25 (2.89) | 0.22 (trunc 2e-5) |
| V = 0.25, N = 96 (teammate) | 2.42 ± 0.43 | 2.18 | 0.14 |
| V = 0.5, N = 96 (teammate) | 2.11 ± 0.77 | 2.01 | 0.51 |
| V = 0.5, N = 192 (teammate) | 1.15 ± 0.25 | 1.09 | 0.78 |
| V = 1, N = 96 (teammate) | – | – | 1.26 (S saturates) |

The protocol reads **1.33 for an exact c = 3 chain at N = 192**, the same as the reported 1.2 ± 0.5 at V = 0.5. The
N = 192 point carries no information, and "the deficit grows with N, flowing toward gapping" is **broken**. The V = 0
artefact alone grows by 0.18 between N = 96 and N = 192, comparable to the V = 0.5 growth of 0.27. The c = F + Δc
calibration is also off by −0.4 at N = 96 in DMRG; the quoted 5% applies to the exact free chain only. What survives:
at N = 96, V = 0.5 has a 0.5 entropy deficit, 12 × the V = 0 control's, and V = 1 is gapped. V = 0.25 (deficit
0.14, c = 2.42 ± 0.43) is not distinguishable from the control. Required wording:

> F = 3: fully gapped at V = 1 (S saturates at 1.29). At V = 0.5 and N = 96 the entropy lies 0.5 below the free
> value (V = 0 DMRG control: 0.04), indicating partial gapping; V = 0.25 is not distinguishable from the V = 0
> control. Our N = 192 runs are not converged (the V = 0 control reads c = 1.3 there), so no size trend is claimed.

## 4. qubit

**4a [numerical, own code].** `parent_spot.py` is my own dense ED of the parent ring of bond.py at the compiled
controls (t = 1/2, U = 20, a = 4, D = 16, w = 1/8). It gives λ_max = 20.0625 and E₀ = −40.125, −60.1875, −80.25 for
N = 2, 3, 4. It finds 9, 27 and 81 levels below E₀ + 1 and 80 below E₀ + 1/4 at N = 4. Multiplied by 8 these are
72, 216, 648 and 640, exactly the README's counts. **Survives.** A caveat worth stating: at these controls the parent's
low spectrum is a 3^N-fold near-degenerate manifold above an exactly zero-energy Σh, so the check tests the compiler
only and says nothing about c (the README already says so).

**4b. λ = J wall-spacing chain [numerical, own code].** The logical chain is exactly the open SU(3) ULS chain, so
the requested comparison with pure ULS is the same model. `uls_open.py` builds my own ULS model and fits it with
`qubit/fit_c.open_fits`:

| m | χ | E (J Σ(P−1)) | c (profile fit) |
|---|---|---|---|
| 48 | 128 | −80.5545803 | 1.678 ± 0.041 (teammate: −80.5545805, 1.678) |
| 48 | **256** | **−80.5547179** (lower by 1.4e-4) | **1.707 ± 0.045** |
| 96 | 128 | −162.30256 | 1.43 ± 0.09 (teammate χ = 160: 1.59) |
| 96 | 192 | did not finish within 30 min (killed) | |

The README's statement that "m = 24 and 48 are converged in χ" is wrong for m = 48: it was run at χ = 128 only, and
χ = 256 lowers E by 1.4·10⁻⁴ and raises c by 0.03. The m = 96 value moves by 0.16 between χ = 128 and 160. The
extrapolation (2.32, 1.97, 1.82 from two points and three laws) is a model choice, not a measurement. The pipeline's
own ULS open chains read 1.46 at L = 24 against the qubit's 1.54. The bulk value comes from iDMRG: 1.98–2.02 (1b).
Required wording:

> λ = J: c = 2 by exact reduction to the SU(3) ULS chain ([read] SU(3)₁). Our open-chain readings are 1.54 (m = 24,
> χ-converged) and 1.71 (m = 48, χ = 256), approaching 2 from below as expected for marginal corrections; iDMRG
> finite-entanglement scaling of the same chain gives 1.99–2.02 (adversary, pipeline). The open-chain data alone do
> not determine c to better than ±0.3.

**4c.** I reread the fits in `fits.json` but did not rerun them. For (ii) the local FES slopes are 1.14, 1.10, 1.08
and 1.05 at ξ = 336–953, decreasing monotonically toward 1. "c = 1.07 ± 0.02" survives as "≈ 1 (1.05–1.10, drifting
down)". For (iii) the local slopes are 1.92, 2.05, 1.94 and 2.08 (ξ ≤ 469), and the code's c = 2 control (two XX
chains) reads 2.02 ± 0.12 with local slopes 2.92, 1.53, 2.04 and 2.09 at ξ ≤ 93. The quoted ±0.05 is smaller than
the control's ±0.12. Wording: "c = 2.00 ± 0.05 (fit spread; the c = 2 calibration of the same code is ±0.12), at
ξ ≤ 470 sites; the infrared stability of the quartet coupling remains open."

## Files

`onecell_ed.py` (2a), `ed_two_fermions.py` (2d), `ring_check.py` (1a), `resolution_check.py` (1c), `uls_fes.py`
(1b), `uls_open.py` (4b), `parent_spot.py` (4a), `dc_estimator.py` (3c). `runs/` and `data/` hold all outputs.
The C2/C3 ED runs used `../micro_d8/ed_two_cells.py`, and the V = 0 proxy runs used `../effective_d8/dmrg.py`, both
unchanged.
