# The locking threshold for a detuned cosine

Take one compact boson with a cosine perturbation whose operator carries lattice momentum q,

  H = H_0 + g ∫dx [ e^{i(β ϕ(x) − q x)} + h.c. ],      (1)

and let x be the scaling dimension of e^{iβϕ}. In the normalization where the Gaussian part is
(1/16π)(∂ϕ)² (Zamolodchikov's), x = 2β².

Shifting ϕ → ϕ + q x/β removes the oscillation. The gradient term then produces

  (1/16π)(2q/β) ∂_x ϕ = (q/8πβ) ∂_x ϕ,      (2)

and a soliton of the commensurate cosine changes ϕ by 2π/β, so (2) lowers the energy of one soliton by

  μ_q = (q/8πβ)(2π/β) = q/(4β²) = q/(2x)      (3)

in units with velocity one. The commensurate (locked) state survives as long as no soliton has negative
energy, M > μ_q, where M is the soliton mass of the commensurate model in inverse sites. The cosine
therefore locks only if

  q < q_c = 2 x M,  that is  ξ_lock := 1/M < 2x/q.      (4)

Checks.
- Free fermions, x = 1 (β² = 1/2). A Dirac mass term m R†L e^{iqx}: the gauge change R → R e^{iqx/2},
  L → L e^{−iqx/2} turns the mismatch into a chemical potential vq/2, which fills the band once it exceeds
  the gap m, so q_c = 2m/v = 2M. Equation (4) gives 2·1·M.
- Luttinger normalization (Giamarchi): H = (1/2π)∫[uK(πΠ)² + (u/K)(∂ϕ)²] + g cos(2ϕ − δx). The shift
  ϕ → ϕ + δx/2 gives −(uδ/2K)ρ with ρ = −∂ϕ/π, a chemical potential uδ/(2K) for solitons of unit charge.
  It equals the soliton gap uM at δ_c = 2KM, and cos 2ϕ has dimension K. Again (4).

- M must be the lightest excitation that carries the cosine's winding. At x > 1 the sine-Gordon model has
  no breathers, so it is the soliton. In the analogue used for the calibration (x = 1.282) the soliton mass
  is measured from the splitting of the two lowest parity states.

Two modes. Off the symmetric line the charge and pseudospin fields mix weakly (M_ab ≈ −0.02 against
M_aa ≈ 0.32 in the effective model, REPORT §9.162). The quartet's winding can then also be taken up by
the pseudospin field. That changes the effective x in (3) only at second order in the mixing, below 1%.
The test allows 10% for it, which is generous.

Which q. The threshold uses the infrared mismatch. The finite chains have larger mismatches, 0.025, 0.022
and 0.0186 at L = 64, 128 and 256, and 0.0166 at L = 512, falling slowly with L. The worst case taken, q₄ = 0.0104, is the
effective-model value 0.0144 less 0.004, the ±0.002 systematic on Q doubled by q₄ = 2(Q − π). With x₄ ≤ 1.29 and the 10%, locking needs
ξ_lock < 2 · 1.29 · 1.10 / 0.0104 = 273 sites.
