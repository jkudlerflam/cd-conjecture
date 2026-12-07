# Reciprocal five-pocket seed

**Certified one-loop outcome.** At the all-real seed with four weak coefficients of spread 18.2713, pair transfer 2↔4 is marginally relevant in the leading continuum theory. For s=10¹¹g² log(E_lin/E), the pole satisfies 0.6201768517494201 < s★ < 0.620176857601763. An independently audited invariant region proves every other transfer divided by P₂₄ tends to zero. The first large operator acts on θ₂−θ₄ and leaves the total charge phase out. A value for the microscopic central charge remains open. IAS Slurm 17873215 completed in 15 s, exit 0:0. [Proof](flow/ESCAPE.md) · [Summary and limitations](README.md) · [Fetched run](RUNS.md).

[The initial table](initial_vertices.json) gives all momenta, signed chirality, cell speeds, antisymmetrized forward and pair matrices, and their velocity-normalized forms. Pocket labels 1 through 5 follow increasing positive momentum. The right movers are at (−k₁,+k₂,−k₃,+k₄,−k₅). Their left partners carry the opposite momenta. In units of τ per cell wave number the speeds in that order are (2.043228, 2.014468, 1.906987, 1.868819, 1.808770) × 10⁻¹⁶. The original-site velocities carry an additional factor seven.

Use τ=λ²g²[(2−√2)/16]² in unit-walk energy. The matrix below gives the coefficient of ρ_Ri ρ_Lj in units of 10⁻⁵g²τ per cell. It includes exchange. In a ring of M cells the momentum-space two-body matrix element has the additional factor 1/M.

| i ∖ j | 1 | 2 | 3 | 4 | 5 |
|---:|---:|---:|---:|---:|---:|
| 1 | 2.428824 | 1.402365 | 13.672073 | 11.895344 | 19.399560 |
| 2 | 1.402365 | 11.986437 | 2.465753 | 19.406788 | 13.670794 |
| 3 | 13.672073 | 2.465753 | 19.391242 | 1.324676 | 11.748889 |
| 4 | 11.895344 | 19.406788 | 1.324676 | 13.670896 | 2.527109 |
| 5 | 19.399560 | 13.670794 | 11.748889 | 2.527109 | 1.278797 |

For the full unscaled vertices f,p in the JSON, set Fᵢⱼ=g² fᵢⱼ/[π(uᵢ+uⱼ)] and Pᵢⱼ=g² pᵢⱼ/[2π√(uᵢuⱼ)] for i≠j, with Pᵢᵢ=0. Here uᵢ is the tabulated speed in units of τ. Both creations in a pair have order R†L†. The positive-momentum ordering in the prior work requires one factor sign(v(+k)) per pair. The diagonal belongs to F. The JSON supplies F/h and P/h for h=10¹¹g².

At the forward Gaussian background the coefficient of h in Δ₁₅−2 is −2.90445310. Six of the ten signs are negative. Full coupled one-loop integrations using the reduced 25 real coordinates and a separately compiled 45-component current tensor identify pair 2↔4 as the fastest growing transfer. Both give ln(E_lin/E) ≈ 6.20177 × 10⁻¹²/g² at the formal pole. The numerical pole refers to the matched five-pocket leading theory. The weak-coupling description loses perturbative control before reaching it. [Physical quartic and seed](../d7_microscopic_checks_20261129/COOPER_N6.md).

The rational input now encloses all three vertex matrices, including the direct and exchange components and the signed dimension shifts. The non-Cooper pair-product chord exceeds 0.00045502160692. At total payload filling 0.421439284983 per cell, the first-order thermodynamic chemical-potential shift is −.00437015132967 g²τ. The largest momentum derivative is 2.9822 × 10¹¹ at fixed filling, compared with 2.3863 × 10¹³ at fixed thermodynamic zero. Both calculations preserve opposite partners under time reversal. [Certified tables](vertices/forward.json) · [Canonical and unconstrained Fermi-point shifts](FILLING.md) · [Independent current calculation](auditor/README.md).
