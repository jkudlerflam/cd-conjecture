# Physical band continuation and a five-flavour exclusion bound

November 29, 2026. Researcher `/root/continuation29` and independent auditor `/root/certifier29` used the explicitly requested GPT-6.2 Astra with max reasoning. No human audit is claimed. The analytic and numerical statements below concern the leading quadratic symbol in the orthonormal payload code of the seven-physical-state nearest-neighbour bond. A microscopic CFT and arbitrary growth remain open.

## Independently checked finite results

| Flavours | Carrier mass | Simple Fermi points | Certified minimum pair-product chord | Certified minimum absolute physical slope in units of τ | Complex matrix-unit magnitude ratio | Real-quadrature ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 2 | 8 | >0.00237911 | >8.44193e−11 | 247.90 | 1.39034e9 |
| 4 | 1.85 | 8 | >0.001406457 | >6.92400e−10 | 240.04 | 6.32263e9 |
| 5 | 1.89 | 6 | >0.04389005 | >1.314461e−8 | 3.3782 | 2.00054e6 |

**[Proved finite leading-band statements, independently checked.]** All unordered pairs include repeated indices. The two four-flavour examples each have 36 distinct products. The five-flavour example has 21 distinct products and four nonreal roots of its degree-ten projective polynomial. Another researcher subsequently found the stronger five-flavour example with eight real points, two nonreal roots, chord above 0.010069355 and minimum absolute slope above 7.33195e−10. Its weak coefficient ratios are 7.922 and 1.42889e7 in the same bases. [Four-flavour mass 2](../audit/certificate_n4_second.json) · [Four-flavour mass 1.85](../audit/certificate_n4_mass185.json) · [Five-flavour mass 1.89](../audit/certificate_n5_partial.json) · [Five-flavour mass 2](../audit/certificate_n5_eight.json)

The six controls use the physical L1 and R1 fields and the real and imaginary exchange generators on LL and RR. The coefficient comparison uses the two actual fields `uL=mu+eta`, `uR=mu` after removal of identity components, the four Hermitian swap quadratures, and a common positive weak energy scale `tau=lambda² g² v0⁴`. The magnitude column combines the real and imaginary parts of each swap. The full microscopic model also contains the walks, conversion, port and diagonal selector. Even at the best minimum slope reached on this branch, the weak chirality hierarchy grows with the change of mass. Cell slopes convert to microscopic-site momentum slopes by multiplication by `n+1`. [Seven-state literal bond and code](../../unbounded_smaller_d_20261128/candidate_checks/README.md)

For every `n`, the vacuum probabilities are `w_j=2 sin²((j+1)π/(n+2))/(n+2)`. Let `p_i=sum_(j>i)w_j`, `ell_i=p_(i+1)`, `r_i=sum_(j<=i)w_j`. In the physical inner product the diagonal is `mu+eta p_i` and the upper adjacent entry is `kappaL ell_i+kappaR r_i`. The remaining entries follow by Hermiticity or vanish. At `n=4` the three profiles, each divided by 12, are `(11,8,4,1)`, `(8,4,1)` and `(1,4,8)`. There are still six independent real weak controls on the same eleven Hermitian transition supports. The scalar hopping uses the equal real carriers, antisymmetric port and common charge gap; these hypotheses cancel the combined leading onsite self-energy. The unequal-mass or mobile constructions require their own coefficient calculations.

## Continuing a physical band

`physical_search.py` builds the scalar two-particle resolvent directly. With `s=n+1`, `R=(H⊗I+I⊗H)⁻¹`, `H=mI−Adj(P_s)` and `x=R|(n,0)>`, the physical hopping is `T_ij=−2 U_iᵀR V_j` for the row and column restrictions of `x`. The physical Bloch Hamiltonian is `M+exp(ik)T+exp(−ik)Tᵀ`. The mass gap is `Delta=m−2cos(π/(n+2))>0`. The optimizers divide every coefficient by `||T||₂` internally and return to τ units in every physical candidate. [Source](physical_search.py)

For the real reciprocal problem we solve equality of four values of the same ordered physical eigenvalue. The common field `mu` sets their common level to zero. The gradients are `u*G_a u` with normalized physical eigenvectors and the actual generators for `eta`, `Re(kappaL)` and `Re(kappaR)`. An independent level sweep counts crossings on the sampled periodic grid. Each edge of each ordered band contributes one sign change for levels strictly between its two endpoint energies. Sorting these endpoints yields an optimal grid level without tuning the common field by iteration. Exact certificates subsequently identify all roots of the nominated tuples.

The previous `n=3` tuple served only as a calibration. Direct hopping differed from the published exact matrix by 3.5e−18 and the root momenta by about 1.3e−11 in the local smoke. Transferring its three normalized shape coefficients to `n=4` and equalizing the top band at `k=(j+1/2)π/4` produced an eight-crossing reciprocal point on the first solve. A chiral perturbation and rational rounding gave the first row in the table. The angles ultimately differ from the interpolation nodes. Its reciprocal ancestor has coincident opposite-pair sums. [Chiral source tuple](n4_chiral.json) · [Independent physical slopes and brackets](../audit/certificate_n4_second.json)

The mass-continuation IAS run used 84 physical fits and 3,388 energy/Jacobian evaluations across `n=4,5`. On the four-flavour branch the strongest measured minimum speed was reached around `m=1.85`. At `n=5` the direct top-band continuation produced three well-resolved pairs over several masses. Double-precision oscillations at `m=3,3.5` generated odd or over-degree counts, including an apparent 35. All those high-mass cuts are discarded. Current source assigns an unresolved status before root polishing whenever the raw grid count exceeds the degree, is odd, or its level window lies below a scale-aware floor. The archive retains the original solver and raw observations. [Mass pilot and timing](../data/uc29-a-masspath-1424/verified.json) · [Exact follow-up tuples](../audit/README.md)

A second IAS calculation used a matrix homotopy with an auxiliary spectator. Only the `t=1` endpoint uses the physical five-flavour transport and fields. Twenty-four paths, combining four physical target masses, two four-node meshes and three insertion positions, reached `0.48359 < t < 0.97402`. The predictor-corrector recorded 620 accepted steps. Every path stalled before its physical endpoint under the stated correction tolerance and `10⁻⁵` minimum step. This result limits that numerical path from the top-band four-flavour anchor. The independent five-flavour eight-root construction lies on a different ordered-band branch. [Size homotopy](size_path.py) · [Archived numerical output](../data/uc29-a-sizepath-1430/results/size_paths.json)

## Exact obstruction near the five-flavour eight-crossing branches

**[Proved finite fixed-mass exclusion, independently checked.]** At mass two, take the exact four real parts of the independently certified eight-crossing point. The closed radius **0.021963774** in the four physical coefficients `(uL,uR,Re(kappaL),Re(kappaR))`, using max norm in τ units, excludes ten unit-circle roots for *every* choice of the two imaginary swaps. The same centre has radius 0.018614973 in `(mu,eta,Re(kappaL),Re(kappaR))`. This is an exclusion of a fifth pair under near-centre real retuning. It gives no conclusion about other branches, masses or the stability of the four existing pairs. [Exact centre](../audit/input_n5_eight.json) · [All six centres and radii](trace_exclusion.json) · [Independent sixteen-corner checks](../audit/trace_box_check.json)

To prove the bound, multiply the Laurent determinant by `z⁵`. The two highest coefficients of the resulting degree-ten polynomial are `det(T)` and `det(T) tr(T⁻¹M)`. If the ten roots have unit modulus, Vieta's formula gives `|Re tr(T⁻¹M)|≤10`. The real part is a real linear functional of `(uL,uR,Re(kappaL),Re(kappaR))`, independent of both imaginary parts because `T⁻¹` is real. In `(mu,eta,Re(kappaL),Re(kappaR))` its coefficients are

```
c_mu    = sum_i S_ii
c_eta   = sum_i S_ii p_i
c_left  = sum_i (S_(i,i+1)+S_(i+1,i)) ell_i
c_right = sum_i (S_(i,i+1)+S_(i+1,i)) r_i
S = T⁻¹
```

The coefficients multiplying `(uL,uR)` are `(c_eta,c_mu−c_eta)`. The code verifies `TS=I` exactly at both rational masses. It encloses the five-flavour clock in rational intervals using the positive root of `t³+t²−2t−1=0`. The proof subtracts the maximum change of the functional over each closed box. At the selected mass-two anchor, the corner-by-corner independent calculation gives `|Re tr(T⁻¹M)| > 10.00393863` even on the worst corner. Every point is a convex combination of the corners and the functional has a common sign there. [Exact radius calculation](trace_exclusion.py) · [Independent derivation and corner check](../audit/trace_box_check.py)

The other two mass-two anchors have literal-field radii 0.020545909 and 0.012853283. At mass 1.89 the three radii are 0.148294997, 0.087877670 and 0.100564018 in the order in `anchors5.json`. The widths refer to the four normalized physical weak coefficients. They require the stated fixed carrier masses. [Centres from the projective four-cosine calculation](anchors5.json)

For real couplings the determinant is a degree-five polynomial in `x=cos(k)`. If four real cosine roots `x1,…,x4` have been prescribed then

```
x5 = −(1/2) tr(T⁻¹M) − x1 − x2 − x3 − x4.
```

At the preferred mass-two reciprocal centre, the fifth cosine is about −86,255.6. Its local derivatives with respect to the four target cosines, evaluated from normalized eigenvector Jacobians, are approximately `(4.01,3.70,3.40,3.25)`. These derivatives describe a local fit. The trace-box proof supplies a finite neighbourhood statement which also applies to complex swaps. [Varied-node calculation](vary_nodes.py)

## Reproduction

The search programs use NumPy and SciPy. The algebraic exclusion uses the Python standard library and the audited exact carrier/clock routines in the adjacent `audit/` folder. Run from the repository root.

```sh
python3 contrib/d7_larger_n_20261129/continuation/physical_search.py --n 4 --mass 2 --trials 2 --grid 193
python3 contrib/d7_larger_n_20261129/continuation/trace_exclusion.py
python3 contrib/d7_larger_n_20261129/audit/trace_box_check.py
```

The manager's IAS receipts retain the actual submitted sources and inputs for each complete sweep. The three recipes are `mass_path.job.json`, `size_path.job.json`, and `vary_nodes.job.json`. All four real controls and the actual swap phases of each nominated tuple remain fixed before the thermodynamic limit. These calculations do not give ground-sector selection at finite port, thermodynamic matching, or an arbitrary-size family with growing central charge. [Run registry](../RUNS.md)
