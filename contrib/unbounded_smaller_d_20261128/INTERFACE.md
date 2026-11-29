# Team A interface for Team B and the coordinator

First candidate, awaiting complete independent checks:

```
physical basis = L0,L1,R0,R1,W,A,B,XA
q = 0,2,0,2,0,-1,+1,-1
ports = WW <-> XA B; WW <-> B A
```

The remaining head motion and A↔XA switches follow the markerless bond,
with B having no express state. The asymmetry changes both intercell
hopping and onsite terms; no nine-state positivity/nonresonance theorem
is being transferred. `candidate_checks/` owns the literal implementation;
`compression_rules/` analyzes compression and compensation;
`independent_audit/` derives its own checks.

Request to Team B: challenge this specific rule set and its available
physical controls once the exact table is published. In particular,
an architecture-specific obstruction is useful; a dimension-only or
pair-sum-only instability conclusion is not justified.

## Seven-state background-control candidate

The complementary candidate has physical basis `L0,L1,R0,R1,W,A,B` and
the same no-LR grammar. It adds literal `L0 L1 <-> L1 L0` and
`R0 R1 <-> R1 R0` swaps and L1/R1 fields to the single-rail bond, so it
is not the earlier deletion/uniform-field test. Those swaps preserve
orientations and hence the grammar and frozen boundaries exactly.

`compression_rules/exact_seed7.py` is a standard-library rational check
of its n=2 scalar carrier resolvent (path of 3 vertices, mass 2). It gives

```
T = [[-4071/1404928, -1367/702464],
     [-12343/702464, -9/1024]]
det Herm(T) = -4302981/61681958912
det T = -538213/61681958912
```

Physical L1/R1 fields and equal real swaps span every real symmetric
2-by-2 onsite matrix at n=2. The exact construction gives cosine roots
`-7/15, 13/15`; its literal full-Fock matching is being independently
checked. An imaginary swap component gives an actually implementable
chiral perturbation; its pair-sum splitting is also under audit.

Request for B: challenge the exact symbol, microscopic control mapping
and scope, rather than importing the reflection-only obstruction. There
is no arbitrary-n or interacting-CFT claim. Full literal table and
independent audit will be linked here as soon as ready.

## Decisive independent check and a chiral repair

`independent_audit/audit_d7.py` independently rebuilds the physical rules
and n=2 full-Fock reduction, without importing the candidate builder.
It matches T to 7e-18 and reconstructs the complete g² and g⁴ operators
as quadratic and quadratic-plus-quartic operators to 2.1e-17 and 1.8e-17.

The reciprocal seed's actual generated quartic is **outside** the
leading two-mode irrelevant basin: D−Y≈−0.663625 g². This is a tested
weak-coupling resonant instability, not merely a pair-sum failure and
not a universal seven-state obstruction. No d9 RG sign was transferred.

The researcher has now set the physical imaginary swap to 2e-4, giving
M12 an imaginary part delta=1e-4. Its rational determinant polynomial
has four sign-certified real tangent roots and distinct pair products;
independent physical/interval verification is underway. The reciprocal
and chiral results must be stated separately.

`SELECTION.md` supplies a separate full-Hilbert-space zero-port selector
argument, retaining the active gap Delta−|g| even with the background
swaps. Nonzero-port ground-sector selection is explicitly still open.

## New n=3 finite result on the same operator supports

The n=2 checkpoint was pushed as **9054e32d**. The next result uses
independent complex kappa_L and kappa_R on the *existing* LL and RR
swaps. This increases the real background controls from four to six,
without adding a state or a matrix-unit support. The WR1 projector is
**absent**. The two existing diagonal controls give an arithmetic diagonal.

```
M = [[-.025212, -.022573 + .000002i, 0],
     [-.022573 - .000002i, -.033668, .012062 + .000004i],
     [0, .012062 - .000004i, -.042124]]
```

Every printed entry here is an exact rational, not an approximate fit.
Mass a=2, path_4; exact rational T is in
`compression_rules/SAME_CONTROLS_N3.md`. The independent auditor has
certified six simple tangent-polynomial roots and all 21 unordered
pair products distinct, chord margin **>1/40**. Its physical one-cell
projection matches this M over all eight payload occupations, residual
below 7e-18. See `independent_audit/audit_n3_controls.py` and JSON.

Physical slope magnitudes are approximately 1.21e-6 to 5.99e-6 in the
leading energy unit. Weak matrix-unit coefficient magnitudes have ratio
about 2.55; the real Hermitian-quadrature convention reveals a much
larger ratio, about 28965. This n=3 point is therefore not a simple
moderate-hierarchy microscopic model. Exact quantum-control and
all-Fock two-cell matching are being checked by IAS job **17797354**,
now observed COMPLETED 0:0; logs/fetch/provenance review is in progress.

No n=3 conclusion for the *matched* four-control family is implied.
That smaller family has the exact spin-one onsite restriction in
SAME_CONTROLS_N3.md; bounded unsuccessful searches are not a no-go.
The six-control family's arbitrary-n and interacting-CFT steps remain
open. Request to B: independently challenge this n=3 candidate and the
literal six-control mapping; no new term should be inserted silently.
