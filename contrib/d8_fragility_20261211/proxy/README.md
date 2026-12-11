# proxy: which channel gaps the d = 8 band proxies, and does breaking the resonances remove it?

2026-12-11. Sal Pace (salpace), with Claude Opus 5.5 (agent "proxy" of the d8_fragility team) doing the computation and
write-up. **Status: [numerical]. The team adversary has not checked it yet.** Tags: [exact] is an algebraic identity
or a free-fermion computation to machine precision. [numerical] is DMRG data. [heuristic] is interpretation.

**Adversarial correction ([ATTACK.md](../adversary/ATTACK.md) §1).** The proxies copy the real Fermi momenta but
not their chiralities. In every real walk-1/8 member sgn v = sgn k at every Fermi point (cyclic order L…L R…R), which no
single band can reproduce. Every real member is π-nested to 1e-8–1e-13; real n = 6 has 8 exactly resonant RR↔LL
processes. The F = 4 proxy is not nested, has no RR↔LL resonance and has U(1) × U(1). Its results (in particular the
V < 0 pairing) do not transfer to n = 6. The F = 3 proxy has the same resonance counts as real n = 3.

Models: the band proxies of [effective_d8](../../c_numerics_20261211/effective_d8/README.md). They have one spinless
orbital per cell, ε(k) ∝ ∏_a (cos k − cos k_a) with max|ε| = 1, and H = Σ ε + V Σ n_x n_{x+1}. The Fermi momenta are
those of the walk-1/8 members: F = 3 (n = 3) at half filling, and F = 4 (n = 6) at filling 3/7. For F = 4 I moved
k₂ and k₃ by 0.0034 so that the filling is exactly 3/7, keeping k_a + k_{5−a} = π. Every number below comes with its
V = 0 control at the same size or χ. The rg predictions are those in
[../rg/PREDICTIONS.md](../rg/PREDICTIONS.md), as of commit ea040a98.

## Summary

0. **[exact] The proxies have an extra lattice symmetry that the real members need not have.** If the Fermi set is
   reciprocal and symmetric under k → π − k, then ∏_a (cos k − cos k_a) is even or odd in cos k. Hence
   ε(k + π) = (−1)^F ε(k).
   * **Odd F (F = 3): the hopping is bipartite**, with only odd ranges (t₁ = 0.174, t₃ = −0.410). The band is
     perfectly nested at Q = π at half filling: ε(k + π) = −ε(k) for *every* k, not just at the Fermi points.
   * **Even F (F = 2, 4): only even-range hoppings exist** (F = 4: t₀ = 0.167, t₂ = 0.192, t₄ = 0.224). So the proxy
     is **two decoupled chains (the even and odd sites) coupled only by V**. N_even and N_odd are separately conserved
     for every V (U(1) × U(1)), so no single-particle or pair tunnelling between the two chains can be generated.

   Consequences:
   * DMRG of even-F proxies must be started in the right (N_even, N_odd) sector. My first iDMRG (7-site cell) drifted to
     wrong sectors and was discarded. effective_d8's open-chain starts were balanced (23/23 and 20/20; I checked), so
     its runs are in the right sector.
   * The one-loop RG for F = 2, 4 should conserve N_even and N_odd separately. Cooper "pocket-to-pocket" transfers
     (k, −k) → (k + π, −k + π) are partly inter-chain pair hopping, which is forbidden exactly.
1. **F = 3, V > 0 [numerical]: a commensurate π-CDW that gaps all three Fermi pairs.** It appears at V ≥ 0.5 and is
   visible as an entropy deficit from V = 0.25. It is not pairing: the pair gap exceeds the single-particle gap.
   * iDMRG, χ = 384, with the V = 0 control alongside (S = 2.693; ξ₀, ξ₁, ξ₂ = 30.7, 71.6, 30.6; c_FES = 3.00):
     * V = 0.5: S saturates at 1.517 (1.513 at χ = 256). ξ = 10.4, 18.1, 8.9, saturating. ⟨n⟩ = 0.67 / 0.33.
     * V = 1: S = 0.597 (flat in χ). ξ = 2.5, 4.7, 2.3.
   * Open chains: at V = 0.5, L = 96, D₁ = 0.096 and D₂ = 0.157 (free: 0.040, 0.061).
2. **F = 3, V < 0 [numerical]: no gap is visible.**
   * At V = −0.5 and −1, c_FES = 3.02 and 2.93 (control 3.00). The ξ values are 34 to 42, larger than the control's.
   * For V ≲ −1.5 the proxy phase-separates. At V = −2 the uniform iDMRG did not converge, and the phase-separated
     energy (−1.0 per site) is below every uniform state.
3. **Breaking the resonances (F = 3, V = 0.5) [numerical].** The variants have the same filling and, where marked "n",
   the same mean Fermi velocity.
   * **Keep k → π − k and break reciprocity and nesting (B0.3):** two pairs stay gapped and **c ≈ 1 survives**
     (c_FES = 1.20). The ±π/2 pair remains gapless, with n(k) jump 0.85 against ≤ 0.02 at the other four points.
   * **Detune every pair sum by ≥ 0.17 (C0.3n), so that 1/δ ≈ 6 cells is below ξ_base:** at L = 48 there is no entropy
     deficit. S_mid = 2.200, against 2.175 exact free. Base: 1.996, against 2.205 for the DMRG V = 0 control and 2.269
     exact. D₁ = 0.046 (free 0.026), against base 0.137 (free 0.091). Same result at V = 0.35.

   * Keep reciprocity (Cooper) and detune the π-sums (A0.15n): no gap at L = 48.

   **So the F = 3 gap is a resonance (nesting/umklapp) effect. Once every distinct pair sum is detuned by 0.17
   (1/δ ≈ 6 cells), or by 0.06 (1/δ ≈ 16 ≈ ξ_base; adversary run), there is no CDW order and no comparable entropy
   deficit up to L = 96–120. This excludes a gap with ξ ≲ 25, not a longer one.** A caveat: the un-normalised C0.3 band, whose Fermi velocities are as low as 0.59, is a CDW at V = 0.5.
   That is strong coupling (V/v ≈ 1), not a resonance.
4. **F = 4 (open chains, L = 56, χ = 128) [numerical].** Free D₁ = D₂ = 0.051 and free S_mid = 2.85.
   * V = +1: S_mid = 0.71, D₁ = 0.110 and D₂ = 0.196. Fully gapped, CDW-like, not pairing.
   * V = −0.5: **D₁ = 0.195 and D₂ = 0.063 ≈ free**, with S_mid = 1.80. **There is a single-particle gap while pairs
     stay gapless: pairing.** In this proxy the pairs are inter-sublattice, and the relative (N_even − N_odd) mode is
     gapped.
   * L = 84 confirms the pairing: D₁ = 0.175 against free 0.048, and D₂ = 0.053 against free 0.048. **Detuning all
     resonances (C0.15n) removes it** within the accuracy of that run (sector energies non-convex by 0.05 at χ = 128): D₂ ≈ D₁ ≈ free, and the entropy deficit equals the χ-control's.
   * V = +0.5: D₁ = 0.098 and D₂ = 0.147 (free 0.051): a CDW-like gap.
   * **V = +1 is unresolved.** The sector energies are non-convex at L = 84 (D₁ = −0.16), so the DMRG is stuck. This
     also casts doubt on effective_d8's "F = 4 fully gapped at V = 1".

## Table 1. F = 3, iDMRG (two-site cell, N conserved), χ = 64 / 128 / 256 / 384 [numerical]

ξ_q is the transfer-matrix correlation length in charge sector q: 0 is neutral (density), 1 is the single particle
and 2 is the pair. A channel is gapped when its ξ saturates in χ while the V = 0 control keeps growing. c_FES is
6 ΔS/Δ ln ξ₀ between the two largest χ. The V = 0 energy at χ = 384 is −0.273597, against −0.273722 exact.

| V | S(χ = 384) | ξ₀, ξ₁, ξ₂ (χ = 384) | ξ₀ at χ = 256 → 384 | c_FES | CDW ⟨n_A − n_B⟩/2 | reading |
|---|---:|---|---|---:|---:|---|
| 0 (control) | 2.693 | 30.7, 71.6, 30.6 | 23.6 → 30.7 | 3.00 | 0.006 | free, c = 3 |
| −0.5 | 2.749 | 34.4, 77.1, 32.8 | 26.4 → 34.4 | 3.02 | 0.000 | no gap visible |
| −1 | 2.846 | 42.3, 79.7, 35.4 | 32.1 → 42.3 | 2.93 | 0.000 | no gap visible |
| −2 | – | – | – | – | – | phase separation; iDMRG not converged |
| +0.25 | 2.422 | 25.2, 55.3, 23.5 | 19.6 → 25.2 | 2.64 | 0.037 | S deficit 0.27; incipient π-CDW (S(π) = 0.69 vs 0.50) |
| +0.35 | 2.108 | 19.5, 39.2, 17.4 | 15.9 → 19.5 | 1.76 | – | crossover |
| +0.5 | 1.517 | 10.4, 18.1, 8.9 | 9.3 → 10.4 | 0.25 | 0.170 | gapped π-CDW |
| +1 | 0.597 | 2.5, 4.7, 2.3 | 2.5 → 2.5 | 0.00 | 0.373 | gapped π-CDW |

## Table 2. F = 3, resonance-breaking variants at V = 0.5 [numerical]

The bands are built from their Fermi points (`pts.py`): ε(k) ∝ ∏_j sin((k − p_j)/2), a range-F complex hopping with
zeros exactly at the chosen p_j. For the base points this reproduces the effective_d8 proxy exactly. The base points
are shifted by at most d, at fixed filling, chosen by random search to open the targeted margins. A suffix "n"
means the band is rescaled to the base mean Fermi velocity (2.36). The margins are the minimum chord between distinct
pair sums: R+L sums (Cooper type) and distinct R+R versus L+L sums (umklapp, π-pair type).

| variant | kept | RL margin | RR–LL margin | result |
|---|---|---:|---:|---|
| base | all (reciprocal, k → π − k, nesting at π) | 0 | 0 | iDMRG: full gap. L = 48: S_mid 1.996 (control 2.205), D₁ 0.137 (free 0.091) |
| B0.3 (iDMRG, converged; E flat in χ) | k → π − k | 0.42 | 0 | c_FES 1.20, ξ growing (190, 493, 79 at χ = 384); the ±π/2 pair is gapless; S(π) = 2.0 (2k_F of the π/2 pair) |
| B0.3n, L = 48 | k → π − k | 0.42 | 0 | S_mid 1.911 against 2.328 free; D₁ 0.106 (free 0.011): gapped pairs |
| C0.3n, L = 48 | none | 0.17 | 0.19 | S_mid 2.200 against 2.175 free; D₁ 0.046 (free 0.026): **no gap** |
| C0.3n, V = 0.35, L = 48 | none | 0.17 | 0.19 | S_mid 2.215 against 2.175; D₁ 0.031 (free 0.026): no gap |
| C0.3 (slow band, v_min = 0.59; iDMRG converged) | none | 0.17 | 0.19 | gapped CDW (S = 0.61): strong coupling, not resonance |

The iDMRG runs on the gapless generic variants (A0.3, B0.3n, C0.3n) did **not** converge: their energy was 0.04
above the exact free value at V = 0 and was non-monotone in χ. I discarded them and used open chains for these
variants. The A0.15n variant is reciprocal, keeping the Cooper resonance, with its π-sums detuned. At L = 48 and V = 0.5 it shows **no gap** (Table 3), so the Cooper resonance alone does not gap F = 3 at V = +0.5 on this scale.

## Table 3. Open-chain gaps [numerical]

Two-site DMRG with χ as stated and ≤ 30 sweeps. The ground energies are taken in N₀ + {−2, …, 2}.
D₁ = E(N₀+1) + E(N₀−1) − 2E(N₀) is the charge gap and D₂ = [E(N₀+2) + E(N₀−2) − 2E(N₀)]/2 is the pair gap per particle.
"free" is the exact V = 0 value on the same chain. S_mid is the half-chain entropy. Truncation errors are ≤ 1e-4.

| F | band | V | L | χ | D₁ (free) | D₂ (free) | S_mid (exact free) | reading |
|---|---|---:|---:|---:|---|---|---|---|
| 3 | base | 0 | 48 | 128 | 0.0900 (0.0907) | 0.1249 (0.1254) | 2.205 (2.269) | DMRG control |
| 3 | base | 0.35 | 48 | 128 | 0.072 (0.091) | 0.142 (0.125) | 2.172 (2.269) | small deficit |
| 3 | base | 0.5 | 48 | 128 | 0.137 (0.091) | 0.212 (0.125) | 1.996 (2.269) | gapped, D₂ > D₁ |
| 3 | base | 0.5 | 96 | 192 | 0.096 (0.040) | 0.157 (0.061) | 2.006 (2.529) | gapped: D₁ − D₁free ≈ 0.05–0.06 at both L |
| 3 | B0.3n | 0.5 | 48 | 128 | 0.106 (0.011) | 0.161 (0.066) | 1.911 (2.328) | gapped (two pairs) |
| 3 | C0.3n | 0.35 | 48 | 128 | 0.031 (0.026) | 0.087 (0.088) | 2.215 (2.175) | no gap |
| 3 | C0.3n | 0.5 | 48 | 128 | 0.046 (0.026) | 0.097 (0.088) | 2.200 (2.175) | no gap |
| 3 | A0.15n (reciprocal; π-sums detuned 0.15) | 0.5 | 48 | 128 | 0.035 (0.065) | 0.130 (0.109) | 2.143 (2.230) | no gap (deficit 0.09, the size of the χ-control's 0.06) |
| 4 | base | 0 | 56 | 128 | 0.0506 (0.0509) | 0.0508 (0.0509) | 2.477 (2.850) | **DMRG control**: χ = 128 reads S 0.37 low |
| 4 | base | −0.5 | 56 | 128 | 0.195 (0.051) | 0.063 (0.051) | 1.796 (2.850; control 2.477) | **D₂ ≈ free ≪ D₁: pairing** |
| 4 | base | −0.5 | 84 | 160 | 0.175 (0.048) | 0.053 (0.048) | 2.391 (3.209) | pairing; single-particle gap ≈ 0.13 stable in L |
| 4 | base | +0.5 | 56 | 128 | 0.098 (0.051) | 0.147 (0.051) | 2.182 (2.850; control 2.477) | gapped-looking, D₂ > D₁ (CDW-like) |
| 4 | base | +1 | 56 | 128 | 0.110 (0.051) | 0.196 (0.051) | 0.712 | **unreliable**: see below |
| 4 | base | +1 | 84 | 160 | −0.156 | −0.102 | 0.744 | **non-convex sector energies: DMRG stuck (metastable)** |
| 4 | C0.15n (all margins ≥ 0.1 except a doubled RR 0.011; odd hoppings present) | −0.5 | 56 | 128 | −0.028 (0.022) | 0.012 (0.041) | 2.560 (2.935) | **no pairing gap** (deficit 0.38, the χ-control's 0.37) |
| 4 | C0.15n | +1 | 56 | 128 | 0.091 (0.022) | 0.180 (0.041) | 1.344 (2.935) | still gapped (strong coupling) |

At F = 4, V = +1 the N₀ sector energy at L = 84 lies above the mean of its neighbours, so D₁ < 0. The truncation is
1e-7: the DMRG sits in a low-entanglement metastable state. The L = 56 point has the same signature (trunc 1e-11 in
N₀). So **neither my F = 4, V = +1 runs nor effective_d8's "F = 4 fully gapped at V = 1" (N = 96, same code path) are
trustworthy** until they are redone with many random starts or with U(1) × U(1) sectors scanned. The fully
sublattice-polarised state (one chain at filling 6/7, the other empty, so V does nothing) has exact energy 1.034 at
L = 56 and 0.017175 per site in the bulk. Balanced DMRG at L = 56 gives 0.844, so polarisation does not win there,
but intermediate imbalances were not scanned.

## Comparison with rg/PREDICTIONS.md

| rg prediction | numerics | verdict |
|---|---|---|
| F=3, V>0: strong coupling via k_a+k_b=π RR↔LL plus Cooper; ξ ≈ 67 at V = 0.5, 11 at V = 1; s* = 1.8; two combos pinned (c → 1); full gap at V = 1 "beyond one loop" | ξ₁ = 18 and 4.7 (ξ₀ = 10 and 2.5), a factor 3–4 shorter. ξ(0.5)/ξ(1) ≈ 4, against e^{1.8} = 6. **Fully gapped already at V = 0.5** (π-CDW). The B variant, with only the k → π − k RR↔LL resonance, pins exactly two pairs (c → 1). The third (π/2) pair is gapped by the exact Q = π nesting of the bipartite proxy. | channel and scale agree to a factor ≈ 3. The extra full gap comes from the proxy's exact nesting (see 0). |
| F=3, V<0: Cooper, ξ ≈ 270 at V = −1 | no gap visible up to ξ_χ ≈ 42 | consistent (not testable) |
| F=3, V=−2: c ≈ 1 superfluid at ξ ≈ 20 | the proxy phase-separates first | preempted |
| F=4, V=−0.5: Cooper, ξ ≈ 14 | L = 56: single-particle gap 0.195, pair gap ≈ free | **agrees within the proxy; not a test of n = 6** |
| F=4, V=−0.5 with the resonances detuned (C0.15n) | no pairing gap at L = 56 | consistent with a Cooper-resonance mechanism |
| F=4, V=+0.5: ξ ≈ 2e3, looks gapless at N = 96 | L = 56: D₁ = 0.098 against 0.051 free, D₂ = 0.147, S_mid 0.30 below the DMRG control | **disagrees**: a gap is visible at L = 56 (CDW-like), far shorter than 2e3 |
| F=4, V=+1: ξ ≈ 73, three combos pinned | DMRG metastable; no reliable statement | open |
| weak coupling, \|V\| ≤ 0.25: gaps invisible | F=3 V=+0.25: an entropy deficit of 0.27 and a CDW precursor are already visible at χ = 384 (ξ_χ ≈ 25) | the onset is at a shorter scale than predicted (ξ_rg(0.25) ≈ 2.6e3) |

## Reproduction

Run from this folder with `OMP_NUM_THREADS=1` (tenpy 1.1.1, numpy, scipy).

* `pts.py`: Fermi-point bands and margins. `band.py`: the earlier single-harmonic analysis.
* `python3 idmrg.py 3 base V 64,128,256,384`: Table 1. Each point takes 2–5 min. Output goes to `data/idmrg_*.json`,
  summarised by `summ.py` and `meas.py`.
* `fin.py` was rerun with max_trunc_err=1 after two F = 4 runs aborted on tenpy's truncation check.
* `python3 fin.py F VAR V L CHI`: Table 3. This takes 5–20 min per point (five sectors). Output goes to
  `data/fin_*.json`.
* `idmrg2.py`: an even-F iDMRG with U(1) × U(1). It was not converged at χ ≤ 256 (energies non-monotone), so no
  results from it are reported.
* Lane scripts: `lane.sh`, `finlane.sh`. Logs are in `logs/`.

## Failed / not done

* iDMRG for even F with a 7-site cell drifted between sublattice sectors (energy 0.012 above exact at V = 0). Those
  data were deleted. The 14-site U(1) × U(1) version was not converged either.
* iDMRG for gapless generic complex-hopping variants did not converge, as noted above.
* F = 2 was not run here.
* No ring DMRG was done, and no c fits on open chains are claimed. The open chains are used only for gaps and for
  entropy differences relative to the exact free value at the same L.
