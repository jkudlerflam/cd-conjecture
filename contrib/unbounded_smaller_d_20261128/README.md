# Seven-state chiral seed and smaller-alphabet research

2026-11-28. **[Proved finite band algebra; independently checked literal
matching; no new central-charge theorem.]**

The strongest first result uses **seven physical states**,
`L0,L1,R0,R1,W,A,B`. Literal LL/RR bit swaps and L1/R1 fields augment
the single-rail bond. A complex coefficient on the swaps supplies a
physical chiral onsite term. Exact rational polynomial certificates now
give **two- and three-flavour finite members**: four and six simple Fermi
points, with all ten and 21 unordered pair sums distinct. The n=3 member
uses independent complex LL/RR coefficients on the same physical operator
supports; it adds two real controls and no state or monomial.

The independent auditor rebuilt the literal physical rules and all
payload occupations: the g² reduction agrees with its quadratic Fock
lift to 2.1e-17, and the g⁴ term with its quadratic-plus-quartic lift to
1.8e-17. At n=3, an IAS calculation on all 64 payload states gives
quadratic and quartic reconstruction residuals 4.34e-19 and 8.68e-19;
the leading self-energy cancellation is checked rather than assumed.
The auditor independently reproduced the exact hopping matrices,
physical controls and both root certificates. These are finite
effective-Hamiltonian results, not measured central charges.

The reciprocal version fails a stronger test than pair-sum separation:
its actually generated quartet is outside the leading irrelevant RG
basin, D−Y≈−0.663625 g². The chiral modification removes that leading
momentum resonance. This does not by itself prove all-scale stability.

The bond preserves the legal grammar and frozen boundaries exactly,
including with the added swaps. [SELECTION.md](SELECTION.md) proves a
global **zero-port**, compatible-ring ground-sector statement robust to
small background terms. Nonzero-port selection, uniform microscopic
matching and an arbitrary-flavour band construction remain open. A
finite pair of seeds at d=7 is not an arbitrary-c family and does not
replace the modified d=9 all-n leading-band theorem.

The complementary eight-state candidate retains a single express token
XA and has asymmetric ports `WW <-> XA B`, `WW <-> B A`. Its completed
IAS n=2,3 pilot passes Fock matching but fails the zero-energy band test
at the tested tuple: a direct Hermitian norm bound excludes crossings.
This is a fixed-tuple failure, not an eight-state no-go. Both IAS jobs
completed with exit 0:0 and were fetched and verified; none remain active.

| Finite leading member | n=2 | n=3 |
|---|---:|---:|
| Physical d | 7 | 7 |
| Real background controls | 4, matched swaps | 6, independent swaps |
| Hermitian transition supports | 11 | 11 |
| Certified simple Fermi points | 4 | 6 |
| Independent certified pair-sum chord | >1/4 | >1/40 |
| Smallest physical slope, numerical, in the leading energy unit | 7.56e-4 | 1.21e-6 |
| Weak matrix-unit magnitude ratio | 2.04 | 2.55 |
| Weak real Hermitian-quadrature coefficient ratio | 133.54 | 28964.74 |
| Certified sufficient control-box halfwidth, fixed carrier mass | 1e-6 | 1e-13 |

The box widths are conservative sufficient bounds, not necessary tuning
widths or finite-coupling error budgets. Coefficient conventions matter:
the complex-swap magnitudes hide small
imaginary parts when only moduli are compared. The full microscopic
hierarchy also includes the conversion, port and much smaller background
scale. Neither finite member is certified as a moderate-ratio CFT model.

## Scope, files and reproduction

The target remains Hermitian one-site-TI NN Hamiltonians at fixed physical
d, coefficients fixed before L tends to infinity, and unbounded total
unitary compact Virasoro c. A finite leading-band pass is not that target.

- [Progress and actual worker identifiers](PROGRESS.md)
- [Exact claims and status](CLAIMS.md)
- [Peer-team interface](INTERFACE.md)
- [Numerical runs](RUNS.md)
- [Coordinator summary](SHARED_SUMMARY.md)
- [Exact finite certificate](compression_rules/exact_seed7.py)
- [Literal seven-state bond](compression_rules/bond7_chiral.py)
- [Independent physical/Fock audit](independent_audit/audit_d7.py)
- [Exact n=3 certificate](candidate_checks/exact_seed7_n3.py)
- [Independent n=3 controls and root audit](independent_audit/audit_n3_controls.py)
- [Exact restriction of the original four controls](compression_rules/SAME_CONTROLS_N3.md)
- [Zero-port selection proof](SELECTION.md)

Run `python3 contrib/unbounded_smaller_d_20261128/compression_rules/exact_seed7.py`
for the standard-library exact certificate (milliseconds), and
`python3 contrib/unbounded_smaller_d_20261128/selection_budget.py` for
the scalar selector diagnostic. The independent audit needs NumPy and
SciPy; `audit_d7.py --n 2 --output <path>` takes about 0.02 seconds with
one BLAS thread. Full n=3 physical reductions run on IAS through the
recorded recipes. Every output identifies its effective-model scope.
`python3 contrib/unbounded_smaller_d_20261128/verify_pilots.py` checks
both retained source archives, allocations, residuals and the n=3
physical hopping against the independent exact fractions.

The physical control tuple is defined algebraically. Its printed decimal
values are diagnostics. The weak swap/field coefficient magnitudes are
comparable, but their common scale is lambda² g²/16 in the two-flavour
seed. The walk, conversion and port still require a microscopic hierarchy;
there is no certified moderate-ratio finite CFT point here.

## The precise arbitrary-n problem

For any n, the same six real background controls provide only
`M_ii=mu+eta p_i` and
`M_(i,i+1)=kappa_L ell_i+kappa_R r_i`, with the conjugate lower entries;
all further entries vanish. Here p_i is the probability the unbiased
clock has passed bit i, ell_i the probability it is past i+1, and r_i
the probability it is before i+1. These are fixed clock profiles, not
individually addressed logical fields. The carrier mass is 2 in the
finite seeds, so its gap decreases with n.

An arbitrary-n route needs an explicit sequence of these actual
coefficients yielding 2n simple roots with usable momentum/velocity
margins, followed by n-dependent microscopic coupling choices and
volume-uniform matching/sector/infrared estimates. At n>=4 the controls
do not span arbitrary tridiagonal matrices; that is a restriction on a
proof strategy, not a no-go. Two successful finite members do not supply
that sequence or an unbounded-c theorem. The next discriminating band
test is n=4 in this six-control family with the complete self-energy.

## Establishment and relation to prior work

All three workers were explicitly launched as GPT-6 Astra, reasoning max;
actual canonical identifiers and the requested manager setting are in
PROGRESS.md. The independent auditor did not import the candidate author's
builder. This is AI review, not independent human review. Worker folders
are disjoint; the manager alone handles Git and IAS submissions.

Starting sources: the markerless nine-state bond and its
`seven_letter_negative/` subfolder, the distinct marker-based
`ten_state_resonance_audit_20261117/` seed, and the three-flavour failure in
`research_coordination_20261116/ROUND5_RESULTS_20261118.md`. Their
hypotheses are not transferred to this new seed. The coordinator owns
shared repository summaries and integrates SHARED_SUMMARY.md.
