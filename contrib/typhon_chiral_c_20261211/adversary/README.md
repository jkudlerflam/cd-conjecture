# Adversary review of the chiral c ladders' Results (2026-12-14)

2026-12-15. Claude Opus 5.5, acting as adversary. All numbers here come from the raw v2 JSONL, recomputed in pure
Python without `analyse.py`. A third-size Typhon run was added.

## Scripts

| file | what |
|---|---|
| `recompute.py` | Δc_2L, raw and control-subtracted, for four χ pairings; S_mid for every χ; the energy flag; sweep counts |
| `profile.py` | the free-ladder midpoint c_2L, and the subtracted slope by window and by cut parity |
| `twosize.py` | the two-size estimators: midpoint, ±3-cell average, and all-cut ΔS_{2L}(2x) − ΔS_L(x) |
| `strong.py` | E, S_mid and leg densities against χ for λ ≥ 0.1 |
| `misc.py` | raw-S two-size c (no S_free); the sweep cap; the own-χ convergence of the λ ≈ λ_HF rows |
| `threesize.py` | n2e4 λ = 0.3 against the control at L = 96, 144 and 192 |
| `n2e4_L144.job.json` | Typhon recipe for the third size |

## Typhon run

The run is `chiralc-adv-n2e4_L144-20261214T204027Z`, Slurm 18057804. It finished COMPLETED 0:0 in 2:40:31 on
typhon-node2, with 4 CPU and 6 G. It is n2e4 at L = 144, λ = 0 and 0.3, χ = 128, 256 and 384.

| L | χ | ΔS_mid − ΔS₀ (λ = 0.3) | Δc₀ (control) | Δc (λ = 0.3) |
|---:|---:|---:|---:|---:|
| 96 | 256 | −0.143 | −0.05 | −0.53 |
| 144 | 256 | +0.137 | −0.20 | +1.90 |
| 144 | 384 | +0.172 | −0.07 | +2.12 |
| 192 | 384 | −0.264 | −0.17 | −0.98 |

The raw S_mid is 1.67, 2.14 and 1.81 at L = 96, 144 and 192. E(144, λ = 0.3) lies 0.0145 above the linear
interpolation of E(96) and E(192). For the control the gap is 0.0025.

## Verdicts

* **(a) Stands, with a wording fix.** The criterion fails because the weak-coupling rows are themselves not
  χ-converged. Between χ = 256 and 384 at 2L, Δc moves by 0.27 to 0.38 and S_mid by 0.04 to 0.15. The control fails
  in the same way. 133 of the 154 stages hit the sweep cap.
* **(b) Stands.**
  * n3e10 at λ = 0.3: S_mid is identical at L = 64 and 128 (0.984), so c ≈ 0.
  * n2e4 at λ = 1: c ≈ 1 depends on the estimator. The all-cut raw-S estimate is 1.00 and the midpoint estimate is
    1.29. The +0.77 energy flag remains.
* **(c) Stands, with a wording fix.**
  * The L = 96 values "c ≈ 0.26 and 0.13" are slope fits on a saturated, gapped profile. They are not c values.
  * For n2e6 at λ = 1 and L = 192, even the χ = 64 state has an energy 4 above 2E(L) − b. Its midpoint entropy is
    0.551, the same as at L = 96. This confirms a defect or metastable state.
* **(d) Weakened.**
  * The numbers reproduce. Every estimator agrees within ±0.06 for n2e4, n3e9 and n3e10. For n2e6 at λ = 0.03 the
    estimators give +0.10 to +0.15.
  * For n = 3, the χ-limited ladders do not resolve the L-dependence. At fixed χ = 256 the control's S_mid grows by
    0.04 (n3e10) and 0.10 (n3e9) from L = 64 to 128, where the free ladder grows by 0.37. The χ_max pair captures
    about half of that growth. So "up to L = 128" overstates the scale that was probed.
  * One loop predicts a null at these couplings, so the test has little power to discriminate.
* **(e) Broken.**
  * The 0.12 ≈ ln2/6 match comes from the midpoint cut only. The ±3-cell average gives −0.70, and the all-cut
    estimator gives −0.55 to −0.60.
  * The L = 144 point has the opposite sign (+0.17, with subtracted slope +2.2), so there is no log trend in L.
  * The verdict is undecided. The claim that the DMRG is "more pessimistic than one loop" is withdrawn.
* **(f) Formula correct, estimator weakened.**
  * The formula is right. For an open chain, S(L/2) = (c/6) ln(2L/π) + ..., so S at 2L minus S at L is (c/6) ln 2.
  * The midpoint-only version is biased on the exact free ladders: it gives 2.39, 1.76, 3.26 and 3.21 instead of F.
    S_free subtraction cancels this bias only at the bare Fermi points and K = 1.
  * Subtracting the control at equal (L, χ) was tested for n2e4 at λ = 0.3. Its χ-increments match the control's
    (0.170, 0.118, 0.035 against 0.181, 0.122, 0.033 at 2L), so truncation bias is not the issue there.
    Commensurability and finite-size effects are.
  * E(2L) − 2E(L) is minus the boundary energy, which can depend on λ through the unmatched edge HF counterterm.
    With two sizes it is not diagnostic. It also missed the n3e10 (L = 128, λ = 0.1) state change.
