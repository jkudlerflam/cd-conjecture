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
