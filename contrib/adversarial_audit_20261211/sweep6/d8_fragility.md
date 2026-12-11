# Sweep 6 / a: d8_fragility rg and vertices (skeptic agent; scripts in scripts_a/)

Summary: flow equations and n=2 projected vertices reproduce exactly; "real members run away" survives beyond one loop.
"Chiral members survive below t_c = 1.12e-3" is a broken number: the second-order vertex induced through orbital 0,
not included, beats the first-order vertex already at t ≈ 8e-6 (coef n=2) and 7e-8 (wall n=2).

* One-loop equations: survive. validate suite reruns (Hubbard g1 0.17293; half-filling dg3 exact; attractive-U pole
  10.48 vs 10.57; two-channel invariant to 1e-12; d7 pole inside certified interval). Own first-order bosonization at the
  wall n=2 vertex gives the β_P/P coefficient 1.53694e7 per t², agreeing to 1e-15; KT sign of P² feedback correct.
* Real members run away: survives. Fermi data k=±0.8094, ±2.3322, v=1.1265e-6, |u0|²=8.391e-7 reproduced; vertices
  (Cooper +54.392, intra-pocket −54.392, inter-pocket 3.9e-7; C=7.6847e6/t²) reproduced. Mechanism: the one-cell term
  −2W n_R0 n_R1 (W=3.335e7) projected with |u0|² gives a rank-1 attractive pair vertex; the exactly resonant Cooper
  cosine is relevant at first order (Δ−2 = −1.54e7 t²), not a one-loop artefact; removing Cooper entries kills the runaway.
  HF shifts vanish for this member. Gap: the first-order vertex is valid only for t ≲ 7e-8 (wall n=2); the induced
  −(2Wt²)²χ00/2 dominates the Cooper entry 18.8× at t=3e-7, 1.9e4× at 1e-5. Same sign, so the verdict strengthens,
  but "weak coupling needs t ≪ 3.6e-4" overstates the window by ~3 orders. In the controlled window ξ ≳ exp(6.5e6) cells.
* Chiral t_c = 1.117e-3: reproduced as computed (C=5.994e4, mismatch 1.92e-4, ℓ*=6.25; 0.97–1.23e-3 over Λ), but broken
  as a survival threshold. At t=1.12e-3 the induced vertex is ~1.4e4× the flowed one and 2Wt² ≈ 1.1 band units. With it
  included: runaway before the cut at t=1e-4 (ℓ=5.1), survival at t ≤ 8e-5. t_c ≲ 1e-4 (factor 2 from RPA normalisation).
  Fock mixing 2W⟨c0†c1⟩ ≈ 50t² is ~25% of T11 at the claimed t_c. The n=11 t_c ~ 1e-12 is a cross-family extrapolation
  (real walk-1/8 Γ = 54, 0.7, 7e-3) used to claim t_c shrinks with n: unverified.
* Vertices: survive. Own mp Bloch vectors: |u0|² = 8.3914e-7 (wall n=2), 1.6854e-19 (wall n=4), 2.55–2.56e-4 (coef n=2).
  Float vs 250-digit projection agree to 1e-16; Γ(n=4)=7.159e-3 confirmed. n=5 1024-bit radii consistent. Tag mismatch:
  item 5 "orbital-(n−1) weight 1 − O(1e-6)" is 1 − 2.6e-4 for coef_n2. n=3/4 arb check and n=6 partial not rerun.
