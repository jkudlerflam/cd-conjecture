# Sweep 2 / a: c_numerics effective_d8 README draft and micro_d8 (Claude Opus 5.5 skeptic agent, own code in scripts_a/)

Summary: the free-band numbers reproduce independently (n=3 Fermi points and velocities, ξ=678 at n=3, N*≈1.7e3 at n=2,
W=4.57e5). Several statements go beyond the data.

* Items 1–2 survive. wall_n3: 6 Fermi points ±0.388825, ±π/2, ±2.752767, |v|=5.0044e-13, 5.2406e-13. log10 v_F = −5.95,
  −12.3, −18.6, −25.0, −31.4, −56.9 for n=2–6, 10 (≈ −6.37 per n). Minor: the chiral n11 member is a different family,
  not on the trend; pairsums.json reports chord 0 for wall members only through k+(−k)=0, while the meaningful resonance
  is k→π−k (e.g. 0.3888+2.7528=π).
* ξ conventions. Their ξ = ‖dP/dk‖_F/2 = 410.7 at n=2 is reproduced; the Dirac length v_D/Δ is ≈1160 cells
  (gap 2Δ = 1.721e-3, v_D = 1). Sweep 1's 2300 used the relative slope and is 2× high (ledger item 12 corrected).
  N*≈4ξ_theirs ≈ 1.4 ξ_phys holds at n=2: c[1721,3442]=2.077 at N=262144.
* n=3 exact entropy at N=262144: c[8,16]=9.83, [64,128]=8.77, [256,512]=7.64, [512,1024]=6.31, [1024,2048]=4.66,
  [2048,4096]=3.44. Monotone toward 3; N*(n=3) ≈ 3–3.5e3, above their predicted ~2.7e3.
* Gap: "c_eff → F with no saturation up to F=6" has no data. Only F=2 runs exist; run_free*.sh list wall3/5/6/10 and
  dyadic11 outputs that are not in data/. The only F>2 run (chiral n11, F=9) reads 66–92–29 up to l=186, unconverged.
  xi.py's coarse grid (spacing up to 7.9e-3) can miss ξ_phys ≳ 1e4 features; treat ξ_max for n≥6 as a lower bound.
* Item 4: W=4.57e5 survives (n2=457047.23, n3=457054.60, n2n3=−914065.16) but the form W(n0+n1−2n0n1) is not exact:
  residual +7.37 n3 and +29.3 n2n3, an intracell U ≈ 29|T00|g², ~200× the 0.132 nn term singled out. The bound g≲1e-4 is
  wrong by their own criterion g²W ≲ v_F (W/v_F=2.5e9): g ≲ 2e-5. Conclusion only strengthens.
* Item 5: F=3 proxy gapped at V=1 survives (own fermionic ED, L=12–20: twofold CDW, charge gap ≈1.2, neutral gap ≈0.5).
  But V=1 is strong coupling (V/t3≈2.4); their own F=2 proxy at V=1 is not gapped (c_fit 1.888 vs free 1.939), which
  undercuts "generic short-range V gaps the resonant real members"; the proxy lacks the graded levels and the real
  dominant interaction (intracell parity/U). Literal-model DMRG at g=0, N=24 gives c_fit 0.19 vs exact free 3.14.
  summary.json is stale and Table 4 is missing.
* micro_d8: not yet checkable; no c claim. N=8 DMRG states are near-product (Smax≈5e-4); the seeded n2 run is metastable
  (E=0.0032378 > 0.0032377). Bug: run_dmrg.py stores trunc=max(chi), not the truncation error.
