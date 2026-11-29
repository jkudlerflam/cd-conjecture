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
