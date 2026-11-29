# Physical band continuation to five Fermi pairs and a five-flavour exclusion bound

November 29, 2026. Researcher `/root/continuation29` and independent auditor `/root/certifier29` used the explicitly requested GPT-6.2 Astra with max reasoning. No human audit is claimed. The analytic and numerical statements below concern the leading quadratic symbol in the orthonormal payload code of the seven-physical-state nearest-neighbour bond. A microscopic CFT and arbitrary growth remain open.

## Independently checked finite results

| Flavours | Carrier mass | Simple Fermi points | Certified minimum pair-product chord | Certified minimum absolute physical slope in units of τ | Complex matrix-unit magnitude ratio | Real-quadrature ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 2 | 8 | >0.00237911 | >8.44193e−11 | 247.90 | 1.39034e9 |
| 4 | 1.85 | 8 | >0.001406457 | >6.92400e−10 | 240.04 | 6.32263e9 |
| 5 | 1.89 | 6 | >0.04389005 | >1.314461e−8 | 3.3782 | 2.00054e6 |
| 6 | 2.566525448184204… | 10 | >0.00088026056668 | >4.34825835e−21 | 28.314 | 2.68050e15 |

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

IAS job 17809541 varied the four cosines independently on three branches at each of two masses. The 48 meshes per branch included packed roots on one side, asymmetric configurations, five four-of-five Chebyshev subsets, and 32 seeded, separated random quartets. Of 288 paths, 282 passed the raw physical band residual and maximum linearized cosine-error tests. The latter requires `max |E_b/(∂E_b/∂cos k)| < 2e−4`. The six rejected fits are retained. The smallest absolute fifth cosine among accepted fits was 50,425.179. The maximum displacement of the four literal coefficients over all accepted fits was below 0.000695 in τ units. All lie inside the corresponding rigorously excluded boxes. The size of the uncontrolled (n=5) region remains open. [Raw varied-node results](../data/uc29-a-nodes5-1434/results/varied_nodes.json) · [IAS receipt](../data/uc29-a-nodes5-1434/verified.json)

## Five pairs on the second six-flavour mass branch

**[Proved finite leading-band statement, independently checked.]** The literal tuple at `m=2.566525448184204447801871395780975078134951` has ten simple roots and two nonreal projective roots. All ten crossings belong to ordered band index 1, counting from zero, and all 55 unordered pair products are distinct. The single imaginary RR amplitude is `1.5e−19` in τ units. This gives a second six-flavour example with five Fermi pairs. Its minimum slope and coefficient spread are substantially less favourable than those of the lower-mass branch developed by the other researcher. [Exact literal input](../audit/input_n6_high_mass.json) · [Independent square-root clock and determinant certificate](../audit/certificate_n6_high_mass.json) · [Other mass branch](../inverse_search/README.md)

The IAS pilot brackets a sign change between masses 2.5 and 2.65 on its second indexed direction (index 1 at both endpoints, directional overlap 0.99372). Its double-precision value `|F0/F5|≈49.68` did not verify five pairs. We independently refined the five nonlinear equations for the real reciprocal determinant at the five zeros of the Chebyshev polynomial `T5(x)`. The five unknowns are the carrier mass and the four real weak controls. The sixth cosine at the refined reciprocal point was approximately +290,603.52, by Vieta. The six alternating extremal signs certify a lower count of five real cosine roots once checked exactly. There are five reciprocal pairs at this step. [IAS original bracket](../data/uc29-a-five6-1435/results/five6.json) · [Refined reciprocal output](high_mass6.json)

`refine6_decimal.py` uses a banded LDLᵀ factorization of the 49-vertex positive pair carrier. Let `Q=R⁻¹`, `w=R e`, `U_i` and `V_j` restrict `w` to a single row and column. Then `Q′=2I`, `w′=−2Rw` and

```
dT_ij/dm = −2 [(U'_i)^T R V_j + (R U_i)^T V'_j − 2 (R U_i)^T R V_j].
```

The six-flavour clock uses `w_j=(1−cos((j+1)π/4))/8`. At each iteration the program interpolates the real reciprocal degree-six determinant from seven real values of `z=exp(ik)` extended off the unit circle, then evaluates it at the actual five target cosines. The linearization uses `d det H = det(H) tr(H⁻¹ dH)` only at the nonsingular interpolation matrices. Three 75-digit Newton updates reduce the largest target determinant divided by `|F5|` from 35.58 to below `1e−50`. A separate calculation rounds the real coordinates, shifts the common field and varies one imaginary swap. Direct Hermitian elimination in the real Cayley chart gives a polynomial `P(q)=(1+q²)⁶ det h` and its uniform-field derivative `C(q)`. At a simple root its orthonormal physical slope is `(1+q²)P′(q)/(2 C(q))`. The exact audit independently resolves the ten simple points. [Decimal derivative solver](refine6_decimal.py) · [Cayley/cofactor cross-check](chiral6_decimal.py) · [Rounded chiral data and individual slopes](high_mass6_chiral.json)

**[Independent numerical derivative check.]** The closing hierarchy test on the *lower* pilot mass uses the physical shifts `A_iσ=−∂σD(k_i)/∂kD(k_i)` for `σ=Im(kappaL), Im(kappaR)` at the reciprocal point. Independently rebuilding the 90-digit Cayley polynomial and solving four signed-ray minimax problems by interval feasibility gives the direction `(8.806150533759,−1)` and maximum first-order momentum shift `1.5970425870e11` per common imaginary increment in τ units. Normalization fixes the smaller absolute direction component to one. Direct root secants at phase amplitudes `±1e−22` reproduce the predicted shifts to maximum error `1.08e−21` relative to the worst shift. The alternative relative-extremal-determinant objective gives `(8.779737298735,−1)`. These directional derivatives guide the finite-phase search. Finite root survival and pair margins are checked at the resulting literal coefficients. [Derivative source](phase_response_check.py) · [Independent numbers](phase_response_check.json) · [Pilot real controls](../audit/input_n6_pilot.json)

**[Independent check of the single-phase ceiling.]** At the same lower pilot mass and fixed real controls, the manager proved that retaining ten unit-circle roots with only one imaginary swap requires `|Im(kappaR)|≤4.35030e−12` or `|Im(kappaL)|≤3.83375e−11`, according to which phase varies. We checked the factorization into ten unit roots and a remaining reciprocal-conjugate quadratic, the Cayley coefficient convention, and the phase degree at each harmonic. Independently, a 105-digit discrete Fourier sum of the physical determinant at 16 angles reproduces the fifth coefficient's RR and LL imaginary slopes `2.5673817681e−9` and `2.9133076077e−10`. The resulting lower bounds after subtraction of the first coefficient are positive on both sides. The numerical ceilings agree through the displayed digits. Both imaginary swaps can vary together outside this single-phase calculation. [Manager’s exact bounds](../algebra/two_off_circle.json) · [Independent Fourier check](one_phase_check.py) · [Numerical results](one_phase_check.json)

## Reproduction

The search programs use NumPy and SciPy. The algebraic exclusion uses the Python standard library and the audited exact carrier/clock routines in the adjacent `audit/` folder. Run from the repository root.

```sh
python3 contrib/d7_larger_n_20261129/continuation/physical_search.py --n 4 --mass 2 --trials 2 --grid 193
python3 contrib/d7_larger_n_20261129/continuation/trace_exclusion.py
python3 contrib/d7_larger_n_20261129/audit/trace_box_check.py
python3 contrib/d7_larger_n_20261129/continuation/refine6_decimal.py --bracket 1 --output /tmp/high_mass6.json
python3 contrib/d7_larger_n_20261129/continuation/chiral6_decimal.py --base /tmp/high_mass6.json --output /tmp/high_mass6_chiral.json
python3 contrib/d7_larger_n_20261129/continuation/phase_response_check.py --output /tmp/n6_phase_check.json
python3 contrib/d7_larger_n_20261129/continuation/one_phase_check.py --output /tmp/n6_one_phase_check.json
```

The manager's IAS receipts retain the actual submitted sources and inputs for each complete sweep. The three recipes are `mass_path.job.json`, `size_path.job.json`, and `vary_nodes.job.json`. All four real controls and the actual swap phases of each nominated tuple remain fixed before the thermodynamic limit. These calculations do not give ground-sector selection at finite port, thermodynamic matching, or an arbitrary-size family with growing central charge. [Run registry](../RUNS.md)
