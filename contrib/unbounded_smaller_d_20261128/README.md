# Seven-state chiral seed and smaller-alphabet research

2026-11-28. **[Proved finite band algebra; independently checked literal
matching; no new central-charge theorem.]**

The strongest first result uses **seven physical states**,
`L0,L1,R0,R1,W,A,B`. Literal LL/RR bit swaps and L1/R1 fields augment
the single-rail bond. A complex coefficient on the swaps supplies a
physical chiral onsite term. At two payload flavours, an exact rational
polynomial certificate gives four simple Fermi points and all ten
unordered pair sums distinct, with unit-circle chord separation >1/4.

The independent auditor rebuilt the literal physical rules and all
payload occupations: the g² reduction agrees with its quadratic Fock
lift to 2.1e-17, and the g⁴ term with its quadratic-plus-quartic lift to
1.8e-17. It separately reproduced the exact hopping matrix, physical
control projection and chiral root certificate. These are finite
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
finite two-flavour seed at d=7 is not an arbitrary-c family and does not
replace the modified d=9 all-n leading-band theorem.

The complementary eight-state candidate retains a single express token
XA and has asymmetric ports `WW <-> XA B`, `WW <-> B A`. An IAS n=2,3
pilot is being submitted; its results cannot inherit the seven-state or
nine-state conclusions. Neither investigation merely reruns the deletion
of both express states with no new physical controls. The immediate next
priority is n=3 with the same seven-state physical controls.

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
- [Zero-port selection proof](SELECTION.md)

Run `python3 contrib/unbounded_smaller_d_20261128/compression_rules/exact_seed7.py`
for the standard-library exact certificate (milliseconds), and
`python3 contrib/unbounded_smaller_d_20261128/selection_budget.py` for
the scalar selector diagnostic. The independent audit needs NumPy and
SciPy; `audit_d7.py --n 2 --output <path>` takes about 0.02 seconds with
one BLAS thread. Full n=3 physical reductions run on IAS through the
recorded recipes. Every output identifies its effective-model scope.

The physical control tuple is defined algebraically. Its printed decimal
values are diagnostics. The weak swap/field coefficient magnitudes are
comparable, but their common scale is lambda² g²/16 in the two-flavour
seed. The walk, conversion and port still require a microscopic hierarchy;
there is no certified moderate-ratio finite CFT point here.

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
