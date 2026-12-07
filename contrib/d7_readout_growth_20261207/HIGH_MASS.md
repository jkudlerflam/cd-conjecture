# A single growing diagonal readout in the large-mass limit

December 7, 2026. **[Proved for the stated normalized schedules, independently
reviewed.]** Fix n≥3 and a unit charged walk. Put u=(2a)⁻², s=4u/(2a)³.
Measure energy in τs. Suppose the two complex physical swap coefficients
in these units stay in a compact set with |κ_L|+|κ_R| bounded below
by a positive constant. Allow the three real diagonal controls to depend
on u, and write D_i=μ+ηp_i+ζw_i in the same units. Along any schedule
with u max_i |D_i|→0 as u→0, the leading symbol eventually has **at most
four unit-circle determinant roots**, counting multiplicity.

This extends the earlier bounded-background proof to diagonal fields
that can diverge on the normalized scale. The constant in the eventual
statement depends on n and on the schedule. The certificate at finite
mass in this contribution lies outside the conclusion's limiting
regime. [Original large-mass calculation](../d7_all_n_20261129/LARGE_MASS.md)

For z=exp(ik), expand the Laurent determinant of M+zT/s+z⁻¹Tᵀ/s.
For a permutation σ let e_i=i−σ(i). The forward transfer in row i
has valuation n−1−e_i in u, and the backward transfer n−1+e_i.
The leading coefficient of each is a fixed signed factorial moment
from the equal-walk physical path. In a term in harmonic q≥1
let N be its backward rows, with q+|N| forward rows. Let d count
diagonal onsite rows and l count lower onsite links. All the remaining
onsite links are upper. Since Σ_i e_i=0, the total transfer exponent is

    (q−1)n + d + 2l + 2 Σ_(i in N)(n+e_i).

Each backward row thus adds at least two powers of u. After division
by u^((q−1)n), every diagonal contribution has a factor bounded
by (u max |D_i|)^d. Finite n makes the determinant expansion finite.
Its normalized surviving terms use only forward rows and upper
onsite links. This proves the same leading estimates for every
q≥1 even when the zeroth harmonic is unbounded.

Take a convergent subsequence of normalized swaps. The ratios ℓ_i/r_i
are strictly decreasing, where ℓ_i=Σ_(j≥i+2)w_j and r_i=Σ_(j≤i)w_j.
Thus at most one limiting upper link b_i=κ_L ℓ_i+κ_R r_i can vanish.
If all b_i survive, the first harmonic has a nonzero limit from the
forward corner and the product of the upper links. If b_c vanishes,
the second harmonic divided by u^n instead converges, up to sign, to

    (Π_(i≠c)b_i)/16 × [C_(n−c,0) C_(1,c+1) − C_(n−c,c+1) C_(1,0)],
    C_(p,q) = (2p+2q+2)! / [(2p+1)!(2q+1)!].

The bracket is nonzero because C_(p,c+1)/C_(p,0) is strictly
increasing in p. Every q≥3 is O(u^(2n)). Dividing by the largest
absolute Laurent coefficient and passing to a further subsequence
therefore gives a nonzero Laurent polynomial of degree at most two.
Multiplication by z^n and the argument principle on a narrow annulus
around the circle bound the eventual count by four. This also covers
unbounded zeroth harmonics.

With μ and η bounded and |ζ|→∞ in these normalized units, all |D_i|
tend to infinity for fixed n because min_i w_i>0. The normalized
transfer and swaps stay bounded, so the spectrum stays away from zero
uniformly in k. These two results leave finite mass, n-dependent
thresholds, vanishing normalized swaps, and stronger compensating
divergent diagonals available. The manager derived the diagonal-row
valuation and the dedicated auditor recomputed it independently.
