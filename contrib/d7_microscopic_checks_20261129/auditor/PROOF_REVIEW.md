# Independent proof review

November 29, 2026. OpenAI Codex, GPT-6.2 Astra, max reasoning. These
are independent AI checks. The physical numerical reconstructions are
described in [the audit record](README.md).

## Nonzero-port selection on compatible rings

**[Checked.]** I checked the coordinator's argument for full rings of
length a multiple of the target cell length \(b\ge2\), minimizing over
charge. The midpoint chemical potential, \(\Delta>|g|\), nonnegative
illegal-pair penalty, and both strict bounds on the physical background
and port are required. [Sector proof](../../d7_campaign_20261129/NONZERO_PORT.md)

* Each elementary move and its adjoint preserves each boundary bit,
  each forbidden LR indicator, total head count and total charge. On a
  boundary the left letter is non-L and the right non-R. Thus an LL or
  RR swap cannot cross. Starting after a boundary the first letter is
  non-R, and before the next boundary the last is non-L. In the
  interior every non-L must be followed by R. This gives exactly one
  live \(L^* H R^*\) factor or one headless \(L^+R^+\) factor, with
  head count fixed in each. A ring with no boundary must be all L or
  all R. [Exhaustive local and short-ring checks](structure.json)
* At an A head after \(j\) bits, multiplication by the parity of the
  first \(j\) bits removes the signed walk. An LL exchange permutes two
  bits in that prefix. An RR exchange changes neither prefix bit.
  Both complex coefficients and both diagonal fields survive the gauge
  unchanged. Conversion pairs form a matching of norm at most
  \(|g|\), including endpoint clocks where conversion can vanish.
* Substituting the midpoint \(\nu\) gives
  \(e_*=(a_{b+1}-a_{b-1})/2\) and excess \(F(b-1)=F(b+1)=\sigma\).
  Strict convexity of \(a_\ell\) gives excess at least \(\sigma\) for
  integral wrong lengths. The adjacent density difference changes sign
  only at \(b\), so the smaller neighboring density gap is
  \(\gamma=\sigma/(b+1)\). A headless cell has bare excess \(-\ell e_*\)
  with \(-e_*=\sigma+a_b-a_{b+1}>\sigma\). Subtracting
  \(\ell\epsilon\) leaves the advertised per-wrong-cell margin before
  cutting at most two incident ports of norm \(\sqrt2|\lambda|\).
* Active-head parity eigenstates of the remaining open runs and fresh W
  clocks give zero expectation of each glued port, which changes the
  parity of each incident factor. The case of two factors can have
  two oriented interfaces, and each term separately has zero
  expectation. A lone live cell contains one head, so its cyclic
  two-head port vanishes. These observations include \(b=2,M=1\).
  The variational replacement may change total charge. An imposed-charge
  ground-sector statement would require a charge-preserving construction.

## Finite port on two open cells

**[Checked.]** Both physical cells are live with full onsite terms,
including the outer sites. The single intervening port is retained.
The local error applies to the ordered \(4^n\) code-multiplet
energies in this geometry. [Finite-port bound](../FINITE_PORT.md)

Write \(U\) for the full background and bound its norm by \(h\).
The one-active/one-W sector is invariant and has bottom greater than
\(h\) when \(\Delta-|g|>2h\). On the even-active sector, min–max on
the code gives \(E_{4^n}\le h\). For \(z\le h\), the charged
complement is at least \(\delta-2h>0\). After eliminating it, the
added W-space matrix has norm at most \(\zeta\), so any eigenvalue in
this strip has \(z\ge-\zeta\). At such \(z\) the excited W-block is
at least \(d-\zeta-h>0\). Replacing the first resolvent by \(A^{-1}\)
costs at most \(B^2(h+\zeta)/[\delta(\delta-2h)]\). The second Schur
elimination costs at most \(\zeta^2/(d-\zeta-h)\). Congruence
preserves both negative inertia and kernel multiplicity at each
\(z\). Thus Weyl's inequality compares equal ordered indices even at
a degeneracy.

For absolute energies restore
\(-\lambda^2v_0^4(1987/3300)\) at \(n=3\), or
\(-\lambda^2v_0^4(31067/51480)\) at \(n=4\), in addition to the
normalized conversion-dependent coefficient times its physical unit
and the projected physical background. A gap difference can incur
twice the single-level error. Summing a symmetrically onsite-split
bond on an open chain gives edge onsites half weight. The open pair
here uses the full onsite convention. The scales and positive margins
in [the examples](../finite_port_bound.json) satisfy the stated inequalities.

## All-orders conversion in the one-body component

**[Checked.]** This applies to the fixed mass-two physical seeds, fixed
equal-length live cells, and order \(\lambda^2\). Vacuum normal ordering
uses total charges zero and two. All intermediate payload occupations
and both active heads are retained. [Coefficient and root proof](../finite/rational_conversion.py)

1. With the A prefix gauge the zero-conversion inverse is a signed copy
   of the two-dimensional Dirichlet Green matrix. Each physical
   conversion changes one head type and its right-neighbor bit.
   The source \(S\) gives \(BA-AB\) at clock coordinates \((n,0)\)
   with \(S^\dagger S=2I\) before endpoint clock weights. Odd
   conversion words cannot return to its one-A subspace. For
   \(R=(H_{\rm active}(0))^{-1}\) and unit conversion \(C\), each
   even coefficient is \(-[(CR)^m S]^\dagger R[(CR)^m S]\), a negative
   semidefinite Gram form. This also checks the integer powers of the
   exact Green denominator.
2. For \(R^{-1}\ge d_0I\), \(\|C\|\le2\), \(2|g|<d_0\), retaining
   \(m=1,\ldots,M\) after zero-conversion scalar subtraction and
   division by \(g^2\) leaves norm at most
   \(2|g|^{2M}(2/d_0)^{2M+2}/(d_0-2|g|)\). This follows by summing
   the geometric tail including the omitted odd powers as a
   conservative bound. The actual omitted even returns are all
   negative semidefinite. Subtracting their own vacuum expectation
   therefore leaves one-body norm at most that same bound, denoted \(e\).
3. At real momentum the Bloch embedding has norm \(\sqrt2\), giving
   symbol error at most \(2e\). For complex tangent parameter
   \(|t|=1\), the unnormalized quadratic matrix polynomial has
   difference at most \(12e\), using \(2\) for \(|1+t^2|\), \(4\)
   for each \(|1\pm it|^2\), and the four one-cell matrix blocks.
   The row/column bound \(A\) on the truncated polynomial gives
   determinant error at most \((A+12e)^n-A^n\) by Hadamard's
   inequality on each column expansion. Cauchy's coefficient estimate
   on the unit circle covers every coefficient, including the leading one.
4. The positive-axis map \(t=(a_N+b_Nx)/(a_D+b_Dx)\) traverses each
   rational interval strictly, including the infinite endpoints
   represented by \((-1,0)\) and \((1,0)\). The sign test handles
   coefficient errors after substitution using absolute column
   weights. Strict signs of the transformed constant and leading terms
   exclude roots at shared finite subdivision endpoints. Descartes
   variation zero or one gives exactly that many roots with
   multiplicity. The nonzero highest tangent coefficient excludes
   \(k=\pi\). The widened certified intervals have strictly increasing
   endpoints.
5. \(|z'(t)|=2/(1+t^2)\) for \(z=(1+it)/(1-it)\). The distance from
   an interval midpoint phase costs at most its full width. Two such
   radii suffice for a unit-modulus product. Taking the integer floor
   of a scaled square root supplies a rational lower bound on
   distances. The positive quartet margins in the retained table hold
   at the individual sampled values of \(g\).

The generic source now checks \(2|g|<d_0\) and disjoint widened boxes
explicitly. The published positive conversion values satisfy both
conditions. Independent higher-precision spectral tests on all 64
payloads at \(n=3\) and both required global charges at \(n=4\) are
summarized in [verification.json](verification.json).

## Four-distinct quartet crossings

**[Checked.]** In the sorted zero-based root order the crossing pairs
are \((2,5)\) and \((3,4)\) at \(n=3\), and \((1,6)\) and \((3,4)\)
at \(n=4\). All four indices are distinct in each case. The respective
open intervals in \(g\) are
\((0.002577738,0.002577740)\) and \((0.000027353264,0.000027353266)\).
[Crossing proof](../finite/quartet_collision.py) · [Rational interval data](../finite/quartet_collisions.json)

On the wider fixed tangent boxes, the reference Hermitian matrix at
each endpoint has minimum absolute eigenvalue at least the absolute
determinant divided by the maximum absolute adjugate row sum, with the
physical scalar restored. The code includes both real and imaginary
parts in this row bound. The uniform symbol variations from the
lower truncated endpoint to any true symbol in the \(g\) interval
are below \(2.88\times10^{-12}\) and \(5.47\times10^{-17}\) at
\(n=3,4\), respectively. Their corresponding endpoint gaps exceed
\(1.06\times10^{-9}\) and \(9.54\times10^{-15}\). Thus all \(2n\)
sign-changing boxes persist throughout the interval. The determinant's
degree bound forces one simple real root in each fixed box. The
resolvent and the resulting unique labeled roots depend continuously on
\(g\) there. Endpoint boxes ordered by their position on the real
tangent axis therefore track the same labels.

For the relative phase \(z_i z_j\overline{z_kz_l}\), a sum of four
radii bounds the product error. On \([a,b]\) an individual radius is
at most \((b-a)/(1+\min_{[a,b]}|t|^2)\). The imaginary-part bounds
at the two fine \(g\) endpoints have strictly opposite signs at each
size. The real part exceeds \(0.9948\) on both whole intervals. The
continuous relative phase therefore reaches \(+1\). This is a
momentum equality for the specified finite-conversion one-body symbol.
A dynamical matrix element requires its own calculation.

The endpoint signs also pass a different calculation using the
researcher's signed-walk series matrices as input. I recomputed the
tangent determinant by real Pfaffians, bisected its roots, widened
each interval to radius \(10^{-13}\), and bounded the least endpoint
singular value by \(|\det h|/\|h\|^{n-1}\). Those endpoint gaps exceed
the all-orders Bloch tail at every point. The imaginary parts at the
two four-flavour endpoints are about \(-2.5363\times10^{-9}\) and
\(+1.9602\times10^{-9}\) with error below \(8.1\times10^{-13}\).
[Independent phase check](quartet_check.json)

**[Checked.]** The finite-g two-particle kernel subtracts the vacuum
and both one-particle contributions before projecting the quartet.
I checked the exact inertia at \(\pm\sigma\), normalization of the
reference adjugate column, and the angle bound obtained by dividing
its residual plus the Bloch perturbation by the gap to the other
bands. With a choice of spinor phase the Euclidean distance of unit
vectors is at most \(\sqrt2\sin\theta\). The embedded wave on a pair
of adjacent cells has norm \(\sqrt2\). Its exterior product with another
such wave has norm at most two. Thus a quartic kernel error costs at
most four times its operator norm in the final matrix element. The
additional spinor and momentum errors are bounded with the two
triangle inequalities for the exterior product. The researcher's
\(3e\) two-particle normal-order tail is conservative.
[Vertex proof](../finite/quartet_vertex.py)

As a numerical cross-check I projected the separately measured physical
quartic matrix at each midpoint using the trace of two rank-one
exterior projectors. The \(K_4\) amplitudes per \(g^2t_0\) are
0.00463196287449 and 0.00172610441433 at \(n=3,4\). The certified
all-conversion absolute matrix elements in units of \(t_0\) lie
between \(2.49549\times10^{-8}\) and \(3.66026\times10^{-8}\) at
\(n=3\), and between \(8.90744\times10^{-13}\) and
\(1.69221\times10^{-12}\) at \(n=4\), throughout the respective
brackets. This establishes a nonzero vacuum-normal-ordered bare
channel at each actual momentum resonance. Its many-body infrared
flow remains open. [Independent Born contraction](quartet_check.py) ·
[All-orders bounds](../finite/quartet_vertices.json)

## Complete Fock reconstruction and residual bound

**[Checked.]** The integer Gram construction works in physical
integer-charge sectors at both \(n=3\) and \(n=4\). For increasing
indices \(a<b\), the ordered-pair Fock lift implements
\(c_a^\dagger c_b^\dagger c_d c_c\) by annihilating \(c,d\) in that
order and creating \(b,a\) in that order, with the parity of occupied
earlier sites at each action. Its two-particle matrix is measured in
the same mask order used for the lift. The exact full-Fock checks
annul the normal-ordered interaction at \(K_2\) and all terms beyond
the lifted two-body kernel at \(K_4\).
[Full-sector integer check](../fock_enclosure.py) · [Completed result](../data/exact/fock_enclosure.json)

After these two coefficients, the omitted normalized return obeys
\(-eI\le T\le0\), where
\(e=2g^4(2/d_0)^6/(d_0-2|g|)\). On occupation \(q\ge1\) its
nonquadratic remainder is
\(T_q-d\Gamma_q(T_1)+(q-1)T_0I\). Its upper bound \(qeI\) follows
from the middle term. The lower bound \(-qeI\) follows from the other
two. The vacuum and one-particle remainders vanish identically.
Diagonal matrix elements give a lower bound on the norm of the
extracted quartic, and its maximum absolute row sum gives an upper
bound. At \(n=4\) the interval \(0.16990660\) to \(0.24728605\)
encloses the \(K_4\) quartic coefficient. The full finite-\(g\)
nonquadratic norm has the additional factor \(g^2\) in units of
\(t_0\) and the stated tail. For example it lies between
\(1.69906472\times10^{-13}\) and \(2.47286175\times10^{-13}\) at
\(g=10^{-6}\).

**[Checked, sharper coefficient norm.]** For the absolute filled-state
quartic eigenvalue \(b\) the manager tests \(bI+W\) and \(bI-W\) in
every Fock sector using exact integer arithmetic. A positive symmetric
Bareiss pivot advances to a positively scaled Schur complement. A zero
diagonal in a positive semidefinite block forces that whole row and
column to vanish, as can be seen in its two-by-two principal minors.
The test explicitly checks those entries before skipping the pivot.
Integral division is verified at every step. The filled-state eigenvalue
attains the resulting bound. The exact full coefficient norms are
\(1934329762522439/20872209600000000\) at \(n=3\) and
\(18202421719645426590247/107131926330032947200000\) at \(n=4\).
[PSD test](../quartic_norm.py) · [Sector ranks and finite-\(g\) bounds](../data/retuned/norm.json)
