# Weak-coupling instability of the all-real five-mode seed

**The physical quartic of the reciprocal seven-state seed drives pair transfer between Fermi pockets 2 and 4 to strong coupling in the spinless one-loop equations.** A validated integration proves this for the specified leading coefficients. The independent current-tensor integration gives the same channel and scale. The first strong operator acts on one relative phase. The final number of gapless modes and the microscopic central charge remain open.

## Physical input and resonances

The physical bond is Hermitian, one-site translation invariant and nearest-neighbour on the alphabet L0, L1, R0, R1, W, A, B. We work in its uniform seven-site cell sector with six payload bits per cell, unit walk, real antisymmetric port ±λ, real conversion g, carrier mass 2.036580773717873, and normalized weak controls μ=.0757138454526473, η=−.01417061978855009, κL=.058813128188646854, κR=.004143871117145559. The four physical weak coefficients μ, μ+η, κL, κR have spread 18.2713. They share the energy scale τ=λ²g²[(2−√2)/16]². The walk, port, conversion and carrier terms have separate physical scales. A sufficient selector on compatible periodic rings bounds wrong cell geometries at suitable head potential and port strength while minimizing over total charge. The calculation here conditions on the specified geometry and states its canonical filling separately. [Literal input](../d7_larger_n_20261129/audit/input_n6_pilot.json) · [Full bond](../d7_microscopic_checks_20261129/literal/README.md) · [Selector hypotheses](../d7_campaign_20261129/NONZERO_PORT.md).

There are ten simple leading crossings of the lowest payload band. Label pockets by increasing positive root. Their right movers are at (−k₁,+k₂,−k₃,+k₄,−k₅), with speeds between 1.80877 and 2.04323 × 10⁻¹⁶ τ per unit of cell momentum. All five opposite pairs have total momentum zero. Every other distinct two-particle momentum comparison, including doubled labels, has chord distance greater than 0.00045502160692. Thus densities and these inter-pocket transfers exhaust the resonant number-conserving contact quartics.

The vertex comes from two port insertions and four conversions on one interface. A parity cancellation in the literal physical paths bounds its global fermionic degree by four. Hence the vacuum, one- and two-particle blocks determine the vertex even at nonzero filling. Contracting the 66-by-66 vacuum-normal-ordered quartic with two-cell antisymmetric Bloch waves gives all 15 independent right–left density entries, ten same-chirality density entries and ten independent pair transfers. The common intrapocket diagonal is counted once. The rational calculation and a separate literal-matrix contraction agree within 7.22 × 10⁻¹⁷ in units of g²τ. [Physical derivation and tables](vertices/README.md) · [Machine-readable exact enclosures](vertices/forward.json) · [Independent projection](auditor/README.md).

## One-loop fate

Let uᵢ be the positive cell speeds divided by τ. Write fᵢⱼ and pᵢⱼ for the signed right–left density and transfer coefficients in units of g²τ. In creation order R†L† use Fᵢⱼ=g²fᵢⱼ/[π(uᵢ+uⱼ)], Pᵢⱼ=g²pᵢⱼ/[2π√(uᵢuⱼ)] for i≠j, Pᵢᵢ=0, and ρᵢⱼ=4uᵢuⱼ/(uᵢ+uⱼ)². Put Dᵢⱼ=Fᵢᵢ+Fⱼⱼ−2Fᵢⱼ. With ℓ=log(E_lin/E), the spinless one-loop equations are

    dFᵢᵢ/dℓ = −Σₖ≠ᵢ Pᵢₖ²
    dFᵢⱼ/dℓ = ρᵢⱼ Pᵢⱼ²
    dPᵢⱼ/dℓ = −Dᵢⱼ Pᵢⱼ − Σₖ≠ᵢ,ⱼ PᵢₖPₖⱼ .

The same-chirality terms contribute to the Gaussian velocities. They cancel at first order in the pair scaling dimensions and yield no chiral shell logarithm. The 25-coordinate evolution and a separately generated 45-entry current tensor agree. The two-channel restriction also reproduces the unequal-velocity spinless ladder equations. [OPE and propagation](flow/README.md) · [Ledermann and Le Hur, Eq. (10)](https://arxiv.org/pdf/cond-mat/9910187).

Choose h=10¹¹g² and s=hℓ. At the Gaussian background Δᵢⱼ−2=Dᵢⱼ+O(h²). The signs are negative for pairs 13, 14, 15, 24, 25 and 35. The largest initial decrease is Δ₁₅−2=−2.9044531031h+O(h²). Pair feedback changes the ranking. Even P₂₄ decreases at the start before becoming the dominant growing transfer.

| Result in the leading continuum theory | Checked value |
|---|---:|
| Maximum initial normalized density magnitude | 1.618371 h |
| Maximum initial normalized transfer magnitude | 1.370830 h |
| Certified pole of the one-loop ODE in s | 0.6201768517494201 < s★ < 0.620176857601763 |
| Independent 45-component tensor estimate | 0.6201768575215 |
| s when the flow enters the verified 2↔4 cone | 79/128 |
| Largest other transfer divided by P₂₄ at that checkpoint | < 0.033982 |

The interval integration retains the physical input enclosures. It verifies existence up to the lower pole bound and a positive cubic gradient potential giving the upper bound. A separate invariant-region argument shows P₂₄>0 diverges and every other transfer divided by P₂₄ tends to zero. On that ray F₂₂/P₂₄ and F₄₄/P₂₄ tend to −0.500175935, and F₂₄/P₂₄ tends to +0.499472319. When the physical couplings first attain a small prescribed perturbative threshold, the other transfers are asymptotically smaller as g→0. This supplies a direction and a weak-coupling crossover scale before the mathematical singularity. [Interval and cone proof](flow/ESCAPE.md) · [Validated trajectory](flow/escape.json) · [Independent cone audit](auditor/cone_audit.json).

For h≪1, the predicted leading logarithm at this first crossover is

    log(E_lin/E_cross) ∼ 6.2017686 × 10⁻¹²/g² .

E_lin is a linear-patch matching energy. One explicit leading-band reference is 10⁻²¹ τ, using cell-momentum patches of half-width 10⁻⁵. At g=10⁻⁹, for example, h=10⁻⁷ and the leading logarithm is about 6.20 million. Finite matching constants and subleading beta functions enter a gap estimate. The operator with the first large coupling is proportional to cos[2(θ₂−θ₄)+φ] and can pin one relative phase. The common charge phase is absent from this operator. Establishing a relative gap, subsequent locking among the other combinations, or a value of c requires infrared control through and below the crossover. In particular this leading result gives evidence against assuming five independently gapless modes for the all-real seed. [Dispersion and cutoff calculation](FILLING.md) · [Channel asymptotics](flow/ESCAPE.md).

There is a conditional robustness statement for the first *weak* threshold. Suppose a matched continuum beta function on these couplings has the displayed quadratic part plus a uniformly bounded cubic remainder, and its initial coordinates are h(X₀+o(1)) for the certified X₀. In scaled time, continuous dependence gives convergence to the one-loop trajectory on each compact interval before s★. The cone faces have strictly inward margins. A cubic remainder perturbs their ratio equations by O(P₂₄), so those margins persist up to a sufficiently small fixed exit threshold ε and dP₂₄/dℓ remains bounded below by a positive multiple of P₂₄². Entering the cone later, at a fixed scaled time arbitrarily close to s★, gives an upper bound on the remaining scaled time proportional to the reciprocal of the large scaled P₂₄ there. Taking that time to s★ yields hℓ_exit → s★. This conditional argument requires control of all extra couplings and velocities sufficient for the stated remainder. Such a bound for the microscopic chain remains open.

## Filling and microscopic limitations

At fixed total payload filling 0.421439284983 per cell, the quartic sea contraction and the fourth-order vacuum one-body term shift the thermodynamic chemical potential by −.00437015133 g²τ. The five individual momenta move. Their largest first-order shift is 2.9822 × 10¹¹g². Holding both the physical fields and the thermodynamic zero fixed gives 2.3863 × 10¹³g². These derivatives illustrate the sensitivity introduced by the small velocities. Reciprocity preserves the five zero-total-momentum pairs while the crossings survive. Altering the normalized data fields is a separate Hamiltonian change. [Fixed-filling and fixed-zero results](FILLING.md).

The proof of runaway covers the one-loop continuum with the calculated λ²g⁴ quartic and the limiting quadratic dispersion. Mapping that flow back to a fixed nonzero microscopic pair (λ,g) would require control of the selected-sector many-cell Hamiltonian, the residual quadratic and interaction terms relative to the slow velocities, and the infrared evolution beyond one loop. The leading hierarchy takes the port expansion first and then g sufficiently small, or requires a joint schedule with appropriate remainder bounds. The geometric selector addresses a different part of that argument. [Claim status](CLAIMS.md) · [IAS reproduction](RUNS.md).
