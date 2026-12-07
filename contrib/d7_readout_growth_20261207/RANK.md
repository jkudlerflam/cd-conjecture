# Local obstruction to holding six cosines fixed and moving the seventh

December 7, 2026. **[Proved and independently interval-checked.]**
At seven bits fix zero imaginary exchanges and order the real physical
parameters as (a, μ, η, κ_L, κ_R, ζ), in the units of the published
symbol. Evaluate the six functions f_j=det h((2j+1)π/12) at the
[high-precision reciprocal centre](continuation/seven_reciprocal.json).
On the closed box of independent halfwidth 1e−22 about that centre,
the six-by-six Jacobian is invertible everywhere. Exactly one tuple
in that box has f_j=0 for all six j. Its remaining cosine exceeds
15718.40273525. Consequently this local family has no continuous
direction that holds the six prescribed cosines and varies the seventh.

Let R be the physical two-charge grid resolvent. Differentiating
R with respect to a gives −2R². Apply the product rule to
T=−2UᵀRV, including the mass dependence of both insertion matrices.
The five weak derivatives are the literal field, swap and WR1
generators. For each fixed momentum, df=Tr(adj(h) dh) remains a
polynomial identity at a zero. The first implementation constructs
the adjugate from the characteristic polynomial. The independent
auditor constructs R and its derivative from the grid sine basis and
replaces single determinant columns to enclose the 36 Jacobian entries.
[Grid and adjugate](local_nodes.py) · [Sine-grid and column check](audit/local_node_check.py)

Write B for the ball-arithmetic box, p for its exact decimal centre,
C for a fixed nonsingular numerical inverse of the midpoint
Jacobian, and r for the physical halfwidth. For the map x↦x−C f(x),
the verified inequalities are

    ||C f(p)||∞ < 8.422e−44,
    κ = sup_B ||I−C Df||∞ < .758469,
    ||C f(p)||∞ + κ r < r.

The contraction theorem proves existence and uniqueness in B, and
κ<1 proves Df invertible on B. The independent evaluation of the
same Jacobian gives the tighter upper bound κ<.000526 at r=1e−22. Repeating the
argument on r=1e−37 puts the unique root in the nested box. The
degree-seven reciprocal polynomial in x=cos k has its six T₆ roots,
which sum to zero. The top subleading Laurent coefficient gives the
seventh cosine −Tr(T⁻¹M)/2 in this box, approximately
15718.40273525972015134. The tested six-node branch hence supplies
six pairs. Changing the prescribed nodes, mass branch or phases
can change this conclusion. Seven arbitrary independent equations
in these six real parameters have no generic independent seventh
control on this branch. [Wide interval](local_nodes_wide.json) ·
[Nested interval](local_nodes.json) · [Independent audit](audit/local_node_check.json)
