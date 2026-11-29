# Five-flavour WR1 audit

November 29, 2026. **[Exact finite leading-band certificates, independently checked.]** Four physical parameter tuples at `n=5,d=7` each give ten simple unit-circle crossings and distinct products for all 55 unordered pairs of roots. Each crossing has one negative and three positive spectator eigenvalues. The raw outputs enclose the physical slopes in the orthonormal cell basis. These are finite leading coefficients. Uniform elimination, interacting stability, and identification of a microscopic unitary compact Virasoro CFT remain open.

| Exact input and certificate | Root chord above | Pair-product chord above | Minimum absolute slope above |
|---|---:|---:|---:|
| [First mass-2 point](../projective/input_n5_first.json) · [certificate](certificate_first.json) | .26730598 | .00026619858 | 7.6725190e−13 |
| [Mass-2 refinement](../search/input_n5_refine_pilot.json) · [certificate](certificate_refine_pilot.json) | .54027900 | .00065465393 | 1.5014275e−12 |
| [Rounded mass-1.89 point](../projective/input_n5_rounded.json) · [certificate](certificate_rounded.json) | .19773096 | .00024271466 | 1.6290842e−11 |
| [12-decimal mass-2 point](../conditioning/input_n5_rounded12.json) · [certificate](certificate_rounded12.json) | .08932463 | .00111745115 | 2.8957821e−13 |

The last two tuples use only one nonzero imaginary exchange quadrature. The 12-decimal controls are `μ=.024314899372`, `η=.005987840689`, `κL=.005712545889+10⁻¹²i`, `κR=−.000859556661`, `ζ=−.095144883110`. The rounded mass-1.89 tuple has the larger slowest speed. Energies in the table are in units `τ=λ²g²w₀²`, with unit-cell momentum and `w_j=|v_j|²` for the normalized six-vertex neutral path. Multiply by `6τ` to express a listed slope per unit microscopic wave number at unit physical site spacing.

## Literal projection and numerical provenance

The extra physical diagonal is `τζ |W R1⟩⟨W R1|`. In every legal cell the head can see bit `i` as its right neighbor only at position `j=i`. A terminal W cannot see R across a frozen seam. Thus the projected operator on all 32 occupations is `τζ Σ_i w_i c_i†c_i`. In physical coordinates the normalized leading diagonal is `μ+η p_i+ζ w_i`, where `p_i=Σ_(j>i) w_j`. The upper exchange diagonal is `κL Σ_(j≥i+2)w_j+κR Σ_(j≤i)w_j` and the lower diagonal is its conjugate. Since `w₂=w₃`, `p₂≠p₃`, and `w₀≠w₁`, the new profile is independent of the prior diagonal controls.

Let `t=2 cos(2π/7)`, the root of `t³+t²−2t−1` in `(1,3/2)`. The first three clock probabilities are `(2−t,4−t²,1+t+t²)/14`; the remaining entries follow by reversal. The checker independently enumerates all 192 physical W words with these exact cubic coefficients, checking the fields and directed swaps on the entire one-cell Fock space. It extends Team A's rational transfer and cubic two-chart interval solver with `ζ w_i` and the extra operator error `|ζ| δw`. The `ζ=0` run reproduces every old eight-root bracket, slope, and root/pair chord at the recorded precision. Source and input SHA-256 hashes appear in every certificate. Derivation, extension and checks by `/root/d7audit`, GPT-6.2 Astra, max reasoning, using Team A's credited code. [Checker](certify_wr1.py) · [Calibration](calibration.json)

## Simultaneous perturbation budget

For the rounded mass-1.89 point, independently perturb each of `μ,η,Re κL,Im κL,Re κR,Im κR,ζ` by up to `2⁻⁵⁶` and mass `a` by up to `2⁻⁷¹`. All ten crossings persist and all 55 products have a chord above `.00018167950`. This is a sufficient leading-symbol box. At each of twenty rational arc endpoints the unperturbed orthonormal Hamiltonian has spectral distance from zero above `1.7794547e−16` after enclosing the cubic clock. The degree-ten determinant exhausts its possible roots in those ten sign-changing disjoint arcs. The 12-decimal mass-2 member has weak halfwidth `2⁻⁵⁹`, mass halfwidth `2⁻⁶⁸`, and pair chord above `.00062916990`. [Mass-1.89 guards](guards_rounded.json) · [12-decimal guards](guards_rounded12.json)

For weak halfwidth `e`, the diagonal perturbation is below `3e`, and each of the two neighboring exchange entries has modulus at most `√2 e`. Thus the total weak operator perturbation is below `6e`. For the mass derivative, the pair inverse satisfies `R′=−2R²`. The column matrices for left/right clock insertions and their derivatives have norms bounded by `‖R‖` and `2‖R‖²`, since their column supports are disjoint. Differentiating `T=−2 Uᵀ R V` and its adjoint bounds the symbol derivative by `24‖R‖⁴`. The code bounds this on a positive-mass interval and allocates the endpoint guard to both perturbations. [Guard implementation](guards_wr1.py) · [First-point guards](guards_first.json) · [Refinement guards](guards_refine_pilot.json)

## Two restricted sensitivity checks

Holding the other six controls fixed on any of Team A's three archived five-bit inputs, no real `ζ` gives ten unit roots. Write `B=T⁻¹M(ζ)`. The two highest subleading coefficients of `det(Tz²+Mz+Tᵀ)/det T` are `tr B` and `tr(T⁻¹Tᵀ)+e₂(B)`. Ten unit roots require magnitudes at most 10 and 45. On the original mass-2 eight-root line the first real-part condition confines `ζ` to `[.371238128004,.371281169811]`. The real part of the second coefficient lies in `[585926036,586107639]` throughout this enclosing interval. Exact rational polynomial arithmetic over the cubic clock gives the other two exclusions as well. The positive tuples above retune several controls. [Proof calculation](zeta_slice.py) · [Output](zeta_slice.json)

A separate check takes the rational centers of the real four-node refits, counts roots directly in both Cayley charts, and propagates the allowed refit error through `−tr(T⁻¹M)/2`. After readout displacements `0,±10⁻⁶` it finds ten reciprocal roots. At `±3×10⁻⁶` it finds eight. This test retains the stated simultaneous four-parameter refit and zero imaginary quadratures. [Refit check](check_conditioning.py) · [Output](conditioning_checks.json)

## Reproduction

Run these standard-library commands from the repository root. The main point check and calibration each take under one second locally. The manager owns all IAS submissions. This audit submitted no job.

```sh
python3 contrib/d7_clock_variants_20261129/n5/audit/certify_wr1.py --calibrate -o /tmp/d7-wr1-calibration.json
python3 contrib/d7_clock_variants_20261129/n5/audit/certify_wr1.py contrib/d7_clock_variants_20261129/n5/projective/input_n5_rounded.json -o /tmp/d7-wr1-rounded.json
python3 contrib/d7_clock_variants_20261129/n5/audit/guards_wr1.py contrib/d7_clock_variants_20261129/n5/projective/input_n5_rounded.json /tmp/d7-wr1-rounded.json -o /tmp/d7-wr1-rounded-guards.json
python3 contrib/d7_clock_variants_20261129/n5/audit/zeta_slice.py
python3 contrib/d7_clock_variants_20261129/n5/audit/check_conditioning.py
```
