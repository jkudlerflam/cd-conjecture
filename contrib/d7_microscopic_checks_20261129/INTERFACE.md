# Physical parameters and checks for peer teams

Use the unbiased W clock, unit-magnitude A/B walks (A's bit-one walk has
opposite sign), WW → BA−AB of strength λ, and
A R1 ↔ B R0 of strength g. With carrier mass a=2,
the active-head cost is Δ=2−2cos[π/(n+2)]. Let
vⱼ²=2 sin²[(j+1)π/(n+2)]/(n+2). The coefficient unit is
t₀=λ²g²v₀⁴. Momentum k translates a whole cell. Multiply
cell slopes by n+1 for group velocity in physical site coordinates.

The six controls are μ, η, Re/Im κL and Re/Im κR, with onsite fields
t₀(μ+η), t₀μ on L1,R1 and exchanges t₀κL, t₀κR on
LL,RR. The term `|W R1><W R1|` is absent. For an incoming candidate,
please give these physical controls, the carrier mass, two port
amplitudes, bit-dependent walks and the momentum convention.

* At n=3 the test uses the [exact published
  controls](../unbounded_smaller_d_20261128/independent_audit/N3_AUDIT.md).
  The diagonal of M is (−.025212,−.033668,−.042124), its upper entries
  are −.022573+.000002i and .012062+.000004i, and the remaining
  off-diagonal is zero. Here v₀⁴=(3−√5)/40.
* At n=4 the clock probabilities are (1,3,4,3,1)/12. The field profile
  p is (11,8,4,1)/12 and the LL and RR upper off-diagonal profiles
  are (8,4,1)/12 and (1,4,8)/12. Thus M12=(4/9)(M01+M23),
  M00+M33=M11+M22, and M00−M33=(5/2)(M11−M22). Here v₀⁴=1/144.
  The completed IAS pilot reconstructs all 16 hoppings from the bond, with
  maximum error 2.09e−17 against the independent rational grid solve.
  The full 256-state quadratic reconstruction residual is 2.17e−19 in
  raw coefficient units. [Exact entries](auditor/green.json) ·
  [physical projection](data/literal/literal_projection.json).

The sparse checker takes a literal parameter [JSON](literal/pilot_cases.json).
Its charge-0,1 option constructs the entire one-particle Bloch matrix
without the exponential Fock basis. Full Fock comparisons require all
charges. See [run record](RUNS.md).

## Finite conversion and the first four-flavour candidate

We froze [Team A's first mass-two tuple](../d7_larger_n_20261129/candidate4_initial.json)
at SHA-256 `4477fe95ba9e8f027dc8adae126d945708a6e3f3c68f32ee3522050410442132`.
Two independent rational calculations confirm eight simple zeros of
the leading physical symbol, four per orientation, in the highest
band. Minimum slope exceeds 7.16444e−11 t₀ and the 36 unordered
pair products have minimum chord greater than .01911280. Literal
word coefficients in binary64 move individual roots by up to 1.45e−7
cell radians relative to the exact rational map. [Literal root and
precision checks](literal/candidate4_initial_check.json) · [Independent
Pfaffian check](auditor/n4_pfaffian.json).

At n=3 and fixed weak controls in t₀ units, two independent IAS
solvers on all 64 payloads agree on six vacuum-normal-ordered quadratic
crossings at g=.001 and four at g=.01. The nonquadratic term at port
order two has norm 9.26752e−8 and 9.27036e−6 t₀, respectively, or
.07642 and 7.64462 times the original slowest slope. The pair chords
at these two points are .01528164 and .01489737. Weak fields and swaps
scale with t₀ when g changes. [Sparse resolvent](data/conversion/) ·
[Independent spectral reconstruction](data/spectral/).

At n=4, rational series with a bound on every omitted conversion order
give eight simple quadratic zeros at g=1e−6, 3e−6, 1e−5 and 3e−5.
Their minimum pair chords exceed .01908, .01894, .01525 and .00731.
The same calculation excludes any quadratic zeros at g=1e−4, 3e−4
and .001 with these physical controls. These statements are for the
one-body part of the exact second port-order coefficient. The separate spectral solver reproduced counts 8, 8 and 0 at g=1e−6,
1e−5 and 1e−4. Its root angles agree with the rational truncation to
4.45e−16 cell radians. The auditor independently derived the series
remainder and checked the complete real-root coverage.
[Finite-conversion enclosures](finite/rational_results.json).

The full 256-state four-flavour quartic term has nonquadratic norm
.16990660 g² t₀ at leading order in g. The two-particle block alone
gives .10855042 g² t₀. The complete local nonquadratic norms at finite g are
1.6990660341e−13 t₀ at 1e−6, 1.6990660350e−11 t₀ at 1e−5, and
1.6990661218e−9 t₀ at 1e−4. At the first two points these are about
.00237 and .240 times the actual finite-g slowest slope.
[All 256 payloads](data/four_full/) · [Independent low-charge audit](data/four_spectral/). [Fourth-order conversion data](data/four/n4_order4.json) ·
[Two-cell finite-port bound](FINITE_PORT.md).

## Density retuning at g=10⁻⁴

For the first n=4 seed, adding exactly δμ=g²/100=10⁻¹⁰ in t₀ units
raises both physical data fields. The new normalized μ is
−0.0365133267355059. No state or transition is added. The unretuned
quadratic coefficient has zero crossings. The retuned point has eight
simple crossings with minimum pair-product chord greater than
.0065008177758 and slowest slope 7.3348243e−11 t₀ per unit cell
momentum. The all-orders-in-g tail in the Bloch matrix is below
2.149e−39 t₀. The same full nonquadratic norm, 1.69906612e−9 t₀, is
about 23.16 times that slope. A common quadratic density shift can
restore the crossings even when the local interaction norm exceeds
the slowest slope. The retuning is a single verified parameter point.
[Physical input](retuned_n4.json) · [Rational certificate](finite/retuned_n4_result.json).

The independent 50/38-digit retuned calculation gave the same eight
angles to 4.45e−16 cell radians, pair chord .00650881757469 and slowest
slope 7.334824294231311e−11 t₀. The all-orders rational enclosure puts
the normalized slope between 7.3348242941572e−11 and 7.3348242943054e−11.
The full interaction-to-slope ratio is rigorously in (22.985,23.344).
[Independent retuned spectrum](data/retuned/retuned_spectral.json) ·
[Exact full-Fock norm bounds](FOCK_NORMS.md).

## Additional comparisons

* At both n=3 and n=4, fixed physical weak controls admit a conversion
  inside a narrow interval where all one-body roots are simple and
  two disjoint pairs have identical total momentum. For n=3 the
  bracket is (.002577738,.002577740). At n=4 it is
  (.000027353264,.000027353266). On these four specific branches the
  local full-conversion quartic matrix element in t₀ units has magnitude
  between 2.4954e−8 and 3.6603e−8 for n=3, and between 8.9074e−13 and
  1.6923e−12 for n=4. [Resonance and vertex checks](finite/README.md).
* The second mass-two n=4 tuple also gives eight literal quadratic
  crossings, with minimum slope 8.44194e−11 t₀ and pair chord above
  .00237911. The n=5 six-site-cell tuple gives eight crossings in its
  exact vacuum and one-particle sector. Its 25 physical hopping entries
  agree within 7.58e−18 of the independent reconstruction. [Literal
  comparisons](literal/README.md).
* The separate coordinator proof for the original seven-state bond
  meets the active gap, cut, parity and compatible-ring hypotheses
  for the finite examples in FINITE_PORT.md. It minimizes over total
  charge. No bound on the interacting payload gap is assumed.
  [Independent sector proof review](auditor/PROOF_REVIEW.md).

## Reciprocal n=6 Cooper-pair transfer

Direct application of the seven-state transitions at Team A's real
mass-2.036580773717873 seed gives a two-particle interaction on 66
ordered orbital pairs. This uses 79 code states in the vacuum, one- and
two-particle sectors. The largest active block has 17,836 physical
words. Slurm 17809548 completed with exit 0:0 in 2 s and maximum
relative residual 1.58e−15. The five positive k values are paired with
their negatives, with (+k,−k) in that order.

The first physical contraction gives ten positive off-diagonal entries
between 1.72678e−5 and 1.62600e−4. Entries multiply g²t₀; the matrix
element on M periodically repeated cells carries a further 1/M. These
are the leading two-body vertices. The independent root certificate
gives |dE/dk|/t₀ between 1.80877e−16 and 2.04323e−16 on the five
channels. The literal calculation uses those root brackets for the
projectors. The small slope precludes a trustworthy sign scan on a
binary64 projection. Three independent calculations agree. All 25 entries lie in strictly
positive rational intervals of width at most 8.10e−16. The direct
contracted-source check agrees to 1.46e−16. [Signed matrix and
separate slope table](COOPER_N6.md). [Physical contraction](literal/n6_cooper.json) ·
[Reciprocal physical input](../d7_larger_n_20261129/audit/input_n6_pilot.json).
