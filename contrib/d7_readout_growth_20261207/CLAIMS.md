# Claims and hypotheses

The finite members use the one-site translation-invariant seven-letter
bond specified in [README.md](README.md), with equal charged walks, the
crossed-bit sign, balanced ports, right-only conversion and one added
WR1 projector. Background coefficients are fixed before the system-size
limit. A pair means one right-moving and one left-moving simple zero
of the leading orthonormal symbol in the selected cell, in the energy
unit τ=λ²g²w₀².

| Status | Result and scope | Check |
|---|---|---|
| Proved at the two literal inputs | Six pairs and 78 distinct unordered products at six and seven bits. All twelve zeros are in a single ordered band at each size. | [Six-bit Arb](audit/six_chiral.json), [six-bit rational](audit/rational_six_chiral.json), [seven-bit Arb](audit/seven_chiral.json) |
| Proved in two parameter boxes | Simultaneous changes of the carrier mass and seven weak quadratures preserve all twelve simple roots and distinct products in the stated boxes. | [Six-bit guards](audit/stability.json), [seven-bit guards and trace](audit/stability_seven.json) |
| Proved at the stated members | The dominant harmonic reaches six at the six-bit reciprocal input and still dominates at the seven-bit chiral input. The latter has two off-circle zeros. | [Six-bit independent extrema](projective/extrema.json), [seven-bit amplitude and residual roots](audit/residual_seven_chiral.json) |
| Proved locally for real exchanges | Fixing the six Chebyshev nodes determines all six real controls on the tested seven-bit branch. The seventh cosine exceeds 15718 there. | [Interval Newton](RANK.md), [independent reconstruction of all 36 derivatives](audit/local_node_check.json) |
| Proved at the two physical sector examples | At g=1/10, λ=1/1024, K=0 and each stated head potential, the selected cell ground pattern has a positive cost per wrong cell on compatible rings, minimizing across charge sectors. | [Finite margins](physical_costs.json), [comparison theorem](../d7_campaign_20261129/NONZERO_PORT.md) |
| Proved at each fixed n under the stated large-mass hypotheses | Compact normalized exchanges bounded away from simultaneous zero and u maxᵢ∣Dᵢ∣→0 permit at most four unit roots eventually. The threshold may depend on n and the schedule. | [Diagonal-row proof and audit](HIGH_MASS.md) |

Seven pairs on different seven-bit nodes or branches, arbitrarily
large pair counts, uniform elimination of charged sectors, stability
against generated interactions and a fixed-d microscopic unbounded-c
Virasoro theorem are open.
