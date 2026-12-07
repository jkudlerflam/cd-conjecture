# Fermi-point motion at fixed filling

The reciprocal leading band has payload filling 0.421439284983 per seven-site cell at the seed's zero of energy. The lowest band is occupied at positive momentum on [k₁,k₂], [k₃,k₄] and [k₅,π], and on their negatives. This follows from the slopes at the ten certified roots and five positive noncrossing bands at each root. A W-code payload particle carries physical charge two. Canonical filling refers to that conserved charge in the uniform cell sector. [Seed and root inertia](../d7_larger_n_20261129/audit/certificate_n6_pilot.json).

The coefficient of λ²g⁴ contains a vacuum-normal-ordered one-body term and a quartic. In τ units both contribute at order g². Write J(k)=(u(k),eⁱᵏu(k)), with u normalized in one cell. For the occupied intervals Ω define

    D_db = ∫_Ω J_d(q) conj(J_b(q)) dq/(2π),
    Σ_ac^sea = Σ_bd W_ab;cd D_db,
    S_i = J(k_i)† [H₄,₁ + Σ^sea] J(k_i).

Here H₄,₁ and W use the physical fourth-conversion matrices divided by v₀⁴. W is extended from ordered orbital pairs by antisymmetry in each pair. The two-cell density has trace twice the filling, since each cell in the interface carries the same occupied density. Equivalently the sea correction is the occupied integral of (J(kᵢ)∧J(q))† W (J(kᵢ)∧J(q)), with ordered orbital pairs. Both contractions agree to 3 × 10⁻¹⁹ in the local calculation.

| Positive root | Vacuum one-body | Sea direct and exchange | Total Sᵢ | dkᵢ/d(g²), fixed filling | dkᵢ/d(g²), fixed zero |
|---:|---:|---:|---:|---:|---:|
| 1 | −.00446957909 | .00004073670 | −.00442884240 | −2.87247 × 10¹¹ | −2.16757 × 10¹³ |
| 2 | −.00444945575 | .00004085620 | −.00440859955 | +1.90860 × 10¹¹ | +2.18847 × 10¹³ |
| 3 | −.00440856774 | .00004111485 | −.00436745289 | +1.41503 × 10¹⁰ | −2.29024 × 10¹³ |
| 4 | −.00438048377 | .00004130562 | −.00433917815 | −1.65737 × 10¹¹ | +2.32188 × 10¹³ |
| 5 | −.00435767902 | .00004146888 | −.00431621014 | +2.98220 × 10¹¹ | −2.38627 × 10¹³ |

The first three number columns multiply g²τ in energy units. At fixed bare fields and fixed thermodynamic zero, the derivative is −Sᵢ/vᵢ at the *signed* positive-k slope vᵢ in τ units. At fixed total filling the thermodynamic chemical potential instead moves by g²τ S̄, where S̄=(Σᵢ Sᵢ/|vᵢ|)/(Σᵢ 1/|vᵢ|)=−.00437015132967. Then dkᵢ/d(g²)=(S̄−Sᵢ)/vᵢ and the signed sum of the five shifts vanishes. A common increase +.00437015132967 g² in the physical normalized data field μ would compensate the mean shift in the projected one-body Hamiltonian. Imposing fixed charge uses a chemical potential conjugate to the conserved charge. A field on the data bits alone implements that compensation only to the stated order in the W projection. The five distinct Sᵢ yield five different momentum shifts even at fixed filling. Neither calculation tunes the individual radii. Reciprocity keeps ±k paired as the radii move.

These are derivatives at g²=0 for the leading port coefficient. At g=10⁻⁹ their largest predicted displacements are 2.98 × 10⁻⁷ at fixed filling and 2.39 × 10⁻⁵ at fixed zero. The exact leading off-resonance chord margin exceeds 4.55 × 10⁻⁴. The unequal velocities make finite-g changes significant, and an interval of validity for the microscopic chain would require bounds on the higher terms. [Quadrature, filling residual and source digests](filling.json) · [Contractions](filling.py).

## Linearization energy

For a momentum patch of half-width 10⁻⁵ around each leading root, the smallest absolute energy difference at an outer edge is 1.8087567041 × 10⁻²¹ τ. The maximum relative departure from the local linear dispersion at the half- and full-width samples is 7.20 × 10⁻⁶. A common reference E_lin=10⁻²¹ τ lies within these sampled outer edges and 4 × 10⁻⁵ is below the quartic chord margin. The 55- and 80-decimal-digit evaluations agree. This fixes a numerical ultraviolet reference in the leading model. The prefactor of an infrared gap would require matching outside these patches and dynamics beyond one loop. [Dispersion samples](linear_cutoff.json) · [Reproduction](linear_cutoff.py).
