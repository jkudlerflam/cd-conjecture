# ladder_fd: total central charge of the leading residue ladder at finite density

Status: FINAL for this pass, adversarially checked (../adversary/ATTACK.md: L1 stands, L2 stands with stronger correction applied, L3 not checked and [heuristic]; the m = 4 point is not NN, λ_like D_4 is range 5) (Claude Opus 5.5 for Sal Pace, 2026-12-11). Nothing here has had human review.

Tags: [numerical] finite computation, script and sizes named; [heuristic] not controlled.
Model: `lad.py` of [ladders_r2/effective](../../../d4_nn_unbounded_20261211/ladders_r2/effective/README.md), imported
read-only through `common.py`. Energies are in units of the leg hop t_m. N is the total particle number and L the
number of rungs. Contents are written (n_0 n_1 … n_{m−1}) by residue. k is the T^m momentum index, so the physical
momentum is 2πk/L. ρ = N/L.

Points: **m = 3** literal mixing point τ = t, W = 10t, X = −2t, Vp = Vm = V, with V = −2.2t (controls −2.3t, −1.8t).
**m = 4** point τ = 0.1, W = 1000, λ_like = 10, λ_un = −1 (effective README item 5). **m = 5, 6 were not reached.**

## Summary

1. **Which contents win [numerical].**
   * m = 3, V = −2.2t and −2.3t: the balanced two-residue content (0, N/2, N/2) is lowest at every size tried
     (N = 2…6, L = 18…54, ρ = 1/9, 1/6, 2/9). All three-residue contents lie above it. This extends M1 to L = 54
     (033 −5.489 < 024 −5.348) and to ρ = 2/9 (L = 27: 033 −4.521 < 123 −4.036 < 222 −3.812 < 006 −3.600).
     At V = −1.8t a single residue wins (L = 24, N = 4 and L = 36, N = 6).
   * m = 4: at N = 4 the content 1111 (one of each residue) is lowest for L = 24, 28, 32, 36, 40. At N = 6 the
     four-residue content 1122 is lowest at L = 24, 32, 36 and 40, but only by 0.009–0.014t above the three-residue
     content 0222. At L = 32, N = 8, 2222 is lowest by 1.9t among the contents computed. That density is
     ρ = 1/m, which is commensurate: the k = 1 level is only 0.019t above k = 0, so the state looks like a crystal.
     **So at m = 4 all four residues stay in the lowest content at finite density, unlike m = 3** (small N only).
2. **m = 3 total c = 1 at ρ ≥ 1/9 [numerical]: the two-residue label mode is gapped** (wording required by
   [../adversary/ATTACK.md](../adversary/ATTACK.md) L2, which extended the data to L = 48, N = 8). At ρ = 1/6 the label gap
   Δ_s = E(0,n+1,n−1) + E(0,n−1,n+1) − 2E(0,n,n) is 0.79, 0.80, 0.77, 0.76t at L = 12, 24, 36, 48 (N = 2…8). It does
   not scale as 1/L; extrapolated it is ≈ 0.73t, i.e. ≈ 0.37t per moved particle. The label twist stiffness L·C_s
   halves every 12 rungs (1.76 → 0.18), and K_s falls through 1 to 0.22. The charge mode is size independent.
   ρ = 1/9 (L = 18–54) and 2/9 (L = 9–27) behave the same way. This is a relevant (Luther–Emery / Ising-like) label
   cosine, not a marginal SU(2) one, since K_s < 1 and falling. Entanglement growth (1.4–1.9) and the second k = 1
   branch at L ≤ 54 are a crossover on the label length scale (~17 rungs). The gap shrinks with dilution (0.14t at
   ρ = 1/12, N = 4). Below ρ = 1/9 the sizes reachable here (N ≤ 4) do not settle it. Upper bound c_total ≤ 2 (two
   residues). Leading-order effective model only; the literal ladder needs r ≲ 0.01 (ladders_r2 M1).
   *The original pass's reading ("between 1 and 2, estimators disagree") is superseded; its raw evidence is kept below.*

   Original item 2 (superseded): **m = 3 total c: between 1 and 2 at accessible sizes. The estimators disagree on whether the label mode stays
   gapless [numerical, N ≤ 6].** The upper bound is c_total ≤ 2, because only two residues are present.
   * For: entanglement growth at fixed ρ and fixed l/L gives c = 1.37–1.74 (ρ = 1/6) and 1.74–1.91 (ρ = 1/9)
     for the mixed sector. The same estimator gives 1.01–1.12 for the single-residue control, where c = 1.
     Level counting in the mixed sector shows a second low k = 1 level whose L·gap is stable between sizes:
     v₂ ≈ 4.7 at ρ = 1/6 and ≈ 2.6–2.8 at ρ = 1/9, against a charge phonon at v ≈ 2.6–2.8 and 2.0–2.1. The
     single-residue control has only one low branch, with the next level at v ≈ 8–9.
   * Against: the bosonic Luttinger zero modes of the label mode scale like a gapped mode. These are the cost Δ_s of
     moving one particle between residues 1 and 2, and the curvature C_s for opposite species twists. From N = 4 to
     N = 6 at fixed ρ, L·Δ_s grows and L·C_s roughly halves, at all three densities and at V = −2.2t and −2.3t. K_s
     falls (0.61 → 0.36 at ρ = 1/6, V = −2.2t). The charge mode and the single-residue control are size independent,
     as a gapless mode should be. Also √(Δ_s C_s) gives v_s ≈ 1.3–1.9, which does not match v₂ (a factor of 1.5–3).
     So the second k = 1 level is not a clean label phonon.
   * Two-size Casimir: Σc·v = 5.18 (ρ = 1/6) and 3.60 (ρ = 1/9). These lie between the c = 1 reading (v_c ≈ 2.7,
     2.1) and the c = 2 reading (v_c + v₂ ≈ 7.4, 4.8). The single-residue control gives c ≈ 0.93–0.98.
   * Reading [heuristic]: the label sector has a gap scale (0.38t per moved particle at ρ = 1/6, 0.14t at ρ = 1/9)
     that is comparable to the finite-size charge scale 2πv_c/L. Entanglement and level counting see the
     short-distance two-component structure. The zero-mode scaling suggests that the label mode flows to a gap,
     which would give c_total = 1 in the thermodynamic limit. N ≤ 6 cannot settle this.
3. **Density window for m = 3 [numerical].** At ρ = 2/9 (L = 27, N = 6) and ρ = 1/3 (L = 12…30) the charge
   compressibility of the mixed sector is negative: E(N+2) + E(N−2) − 2E(N) < 0 in the content (0, N/2±1, N/2±1).
   At ρ = 1/3 the low levels are also almost k independent. So the mixture clusters at higher density. A positive
   compressibility, i.e. a liquid, was found only at ρ ≤ 1/6 (L·Δ_c = 15.3, 15.1 at L = 24, 36).
4. **m = 4: c cannot be scored by ED here [numerical].** Label exchange runs through τ = 0.1 and is tiny. The 1111
   ground multiplet at N = 4 is nearly fourfold degenerate at every k. Its width is 0.0030, 0.0070, 0.0133,
   0.0220, 0.0333t at L = 24, 28, 32, 36, 40, against a charge spacing (k = 1 minus k = 0) of 0.41t to 0.18t. The
   label velocity is therefore ~1/10 to 1/100 of the charge velocity at these densities. Casimir would read about
   1 + 3·v_label/v_charge ≈ 1, and entanglement needs N ≫ 4 per label. A fixed-density pair with balanced content
   (N = 4, 8) is out of reach except at the commensurate ρ = 1/4, which looks crystalline.
5. **Does total c grow from m = 3 to m = 4? Not established.** m = 3 is bounded by 2 (two residues) and probably
   tends to 1. At m = 4 all four residues are present, which makes up to 4 possible, but the label sector is far too
   slow for any finite-size c estimate at N ≤ 8. For that question the right tool is the label-chain DMRG
   (effective README item 5: c_label = 3.17 at N = 48), plus a check that the fitted label chain reproduces the
   ladder multiplets above. That was not done here.

## Estimator calibration (`calib_ff.py`, `data/calib_ff.txt`)

Hard-core bosons on a ring (exact c = 1) at the same N, L: two-size Casimir gives c = 1.003 (ρ = 1/6) and 1.001
(ρ = 1/9). The zero modes v = L√(ΔC)/q and K = πLC/(qv) give v = v_F and K = 1.000. This normalization, q = number of
species touched, is the one used for all `lutt` numbers. Lines in `data/lutt_*.jsonl` written before the
normalization fix store v, K from an older formula. `analysis.py` recomputes v and K from the stored Δ and C.
In-model control: the single-residue sector (expected c = 1) gives Casimir c = 0.93–0.98 and entanglement growth
c = 1.01–1.12.

## Key tables (m = 3, V = −2.2t unless stated) [numerical]

Zero modes (`lutt.py`; L·Δ and L·C should be constant for a gapless mode):

| ρ | L, N | mode | L·Δ | L·C | v | K |
|---|---|---|---|---|---|---|
| 1/6 | 24, 4 / 36, 6 | charge (mixed) | 15.3 / 15.1 | 2.00 / 1.95 | 2.77 / 2.71 | 1.14 / 1.13 |
| 1/6 | 24, 4 / 36, 6 | label 1↔2 | 19.2 / 27.7 | 0.72 / 0.36 | 1.86 / 1.58 | 0.61 / 0.36 |
| 1/6 | 24, 4 / 36, 6 | single residue | 5.34 / 5.27 | 2.01 / 1.97 | 3.27 / 3.22 | 1.93 / 1.92 |
| 1/6, V = −2.3t | 24, 4 / 36, 6 | label 1↔2 | 22.4 / 32.7 | 0.64 / 0.29 | 1.90 / 1.54 | 0.53 / 0.30 |
| 1/9 | 36, 4 / 54, 6 | label 1↔2 | 11.1 / 15.3 | 0.57 / – | 1.26 / – | 0.71 / – |
| 2/9 | 18, 4 / 27, 6 | label 1↔2 | 24.7 / 31.6 | 1.35 / 0.74 | 2.88 / 2.42 | 0.73 / 0.48 |

(At L = 54 the twisted, complex 1.2M-dimensional sector was too large in memory and was not run.)

Low k = 1 levels above the k = 0 ground state, written as L·gap/2π (`spectra.py`):

| L, N | mixed (0, N/2, N/2) | single (0, 0, N) |
|---|---|---|
| 24, 4 | 2.59, 4.78 | 3.62, 7.66 |
| 36, 6 | 2.78, 4.65 | 3.40, 9.42 |
| 36, 4 | 2.00, 2.78 | 3.05, 8.47 |
| 54, 6 | 2.12, 2.61 | 2.92, 8.27 |

The mixed sector also has a low level at k = N/2 (momentum 2π·n_species): 0.444, 0.279, 0.230t at
(24, 4), (36, 6), (36, 4). Its energy agrees within about 10% with π²C_c/2, a π twist of all particles. That is a
charge-current state, so it does not by itself show a label mode.

Entanglement growth (`ent.py`, `ent_fit.py`, `data/ent_fit.txt`): c = 3[S(L₂, l₂) − S(L₁, l₁)]/ln(L₂/L₁) at
equal l/L, using blocks of whole residue periods (l ≡ 0 mod 3):

| ρ | sizes | mixed | single residue |
|---|---|---|---|
| 1/6 | (24, 4) → (36, 6) | 1.74 (l/L = 1/4), 1.37 (1/2) | 1.09, 1.01 |
| 1/9 | (36, 4) → (54, 6) | 1.91 (1/6), 1.74 (1/3) | 1.12, 1.02 |

## Caveats

* N ≤ 6 particles throughout, which is 3 per residue. A label gap and a slow label mode are hard to tell apart.
  Two-size fits only; no 1/L³ corrections were controlled.
* Entanglement from a ground state with near-degenerate label orderings (a cat-like superposition) can add up to
  ln 2 at small l/N. That inflates the mixed-sector growth estimates.
* The effective model only (leading order). The literal-ladder hierarchy caveat of the mixing README and ATTACK.md
  (r ≲ 0.01 needed at m = 3) applies to everything here.
* m = 4, N = 8 used a restricted content list at L = 32 (0044, 0035, 0008 and others were not computed; at N = 6
  those types were far above). An L = 48, N = 6 run (1122 vs 0222) was stopped unfinished after 15 min.

## Files

`common.py` (points, read-only import of lad.py), `spectra.py` (levels per content and k), `best.py` (content
landscape), `lutt.py` (zero modes), `ent.py` (ring entanglement of the k = 0 ground state), `ent_fit.py`,
`analysis.py` (Casimir, k = 1 velocities, zero modes), `calib_ff.py`, `run_dense.sh` (ρ = 1/3, 2/9; its N = 10
content strings are mis-parsed, ignore those lines), `dims.py`. Data in `data/` (`spec_*.jsonl`, `lutt_*.jsonl`,
`ent_*.json`).
