# Sixth harmonic from one WR1 readout

December 7, 2026. **[Proved for this reciprocal leading symbol]** The
unbiased seven-state bond with six bits per selected cell, equal charged
walks, balanced signed ports, right-only conversion, two physical fields,
two real swaps and one diagonal `|W R1><W R1|` has a finite member with
twelve simple Fermi points. The determinant's constant and first five
harmonics together have amplitude below `1.9864e-39` times the sixth
harmonic amplitude. The certified dominant index therefore reaches six,
after the previous five-bit, index-five witness on this support. This
result applies at order `τ = λ²g² w₀²` in the selected full-Fock space.
Reciprocal root pairs have coincident product one. The separate chiral
certificate accounts for any nonresonance claim. Arbitrary growth and
the interacting microscopic central charge remain open.
[Exact physical controls](../points/reciprocal_first.json) ·
[Independent rational extremum proof](extrema.json) ·
[Separate interval audit](../audit/reciprocal_first.json)

## Search

Let `F₀ + 2 Σ_{j=1}^6 Fⱼ cos(jk)` be the real reciprocal determinant
of `M + zT + Tᵀ/z`, `z=exp(ik)`. Its highest coefficient is `F₆=det T`.
The ratio `F₅/F₆=tr(T⁻¹ M)` is linear in the five physical controls
`(μ,η,κL,κR,ζ)`. In particular the new coordinate enters only as
`ζ diag(w₀,…,w₅)`. At each carrier mass we project these five coordinates
onto the four-dimensional trace kernel. The equation `F₄=0` is quadratic
plus a constant, which fixes the radial scale when the scale is real.
The remaining `F₃=F₂=F₁=0` homogenize to degrees three, four and five in
four coordinates. We reuse the previous degree-ten Macaulay matrix to
recover candidate real directions. The surviving `F₀` can then change
sign as the physical carrier mass varies. Adding a sixth zero at
`cos k=0` to the five fixed `T₅` zeros would give a double root,
since `T₅(0)=0`.
[Projective search](trace6.py) · [Previous four-variable pencil](../../d7_larger_n_20261129/inverse_search/partial.py)

**[Numerical]** The local three-mass smoke returned 63 candidate
directions. Its widely separated masses gave four sign changes between
candidate branches. Polishing each endpoint to 90 digits preserved the
signs, but midpoint correction did not connect the endpoints on these
four coarse pairings. The manager then ran 34 positively gapped masses
from 1.855 through 3.3 on IAS. The pencil found 779 real candidate
directions and 15 pairings with a change of sign. These counts concern
the recovered candidates. The first five fine-mesh pairings also failed
the fixed-mass branch correction. The other ten passed it through the
first 14 steps.
[Local pilot](pilot.json) · [Coarse branch challenges](fixed_pilot.json) ·
[IAS signed pairs](../data/d7wr-dec07-six-2130/results/trace6.json) ·
[Tight-pair follow-up](fixed_scan.json)

At each accepted mass, the independent correction uses 90-digit banded
LDLᵀ of the literal `7×7` charged grid and samples seven nonzero real
`z` to interpolate the full Laurent polynomial. Pivoted determinant
gradients give Newton updates to the five physical controls, imposing
`F₁=…=F₅=0`. Bisection and safeguarded secants in mass gave the three
rows below. The last column uses the directly rebuilt determinant at
the displayed full-precision source. The table entries are rounded.
[Fixed-mass reconstruction](fixed_mass.py) · [Literal candidate coordinates](fixed_hits.json)

| IAS pair | Carrier mass | `F₀/F₆` | `max(abs(F₁),…,abs(F₅))/abs(F₆)` below |
|---|---:|---:|---:|
| 5 | 1.97368063923296435147 | −0.001053 | 1.2e−73 |
| 6 | 2.08324430585333224457 | 0.036070 | 5.2e−73 |
| 7 | 2.19208809468841549659 | 0.005577 | 1.8e−71 |

The parent team's separate 448-bit six-node fit at pair 5 gave the
terminating decimal tuple in `points/reciprocal_first.json`. That tuple
is the one certified below. The 90-digit fit provides a second route
to its small neighbourhood.
[Simultaneous physical fit](../fit6.py) · [Fit at pair five](../six_proposal_5.json)

## Exact count and sensitivity to rounding

The certificate computes the charged hopping by exact rational row
transfer at the supplied terminating-decimal mass. Dyadic enclosures
of `√2` and `√3` bound the clock weights and all seven momenta
`k=jπ/6`, respectively. Every determinant is evaluated by a signed
subset expansion of the Hermitian `6×6` matrix. An entrywise error
`e` and centre-entry bound `b` in the complex `|Re|+|Im|` norm give
the determinant error `6! [(b+e)^6−b^6]`. A discrete cosine transform
with half endpoint weights encloses every `Fⱼ`. The nonzero signs at
the original tuple are `−,+,−,+,−,+,−`. By continuity and the degree
six in `cos k`, each of the six open intervals contains exactly one
simple root. Reflection gives all twelve momenta. The certified
lower bound on `|F₆|` is `1.295554e−26` in the determinant of the
symbol scaled to τ units.
[Rational and integer certificate](extrema.py) · [Outward-rounded bounds](extrema.json)

Simultaneous nearest rounding of the actual mass and **all five** real
controls to the stated number of absolute decimal places gives the
following exact counts on this branch. At 15 through 17 places, the
constant coefficient dominates the six harmonics. At 18 places a
whole-interval derivative and sign cover isolates three simple cosine
zeros. At every tested precision from 19 to 24 the seven extremum
signs alternate. This check measures the given reciprocal rounding
schedule only.

| Decimal places | Simple Fermi points | Tested condition |
|---|---:|---|
| 15, 16, 17 | 0 | Constant-coefficient dominance |
| 18 | 6 | Three cosine zeros exhaust `[-1,1]` |
| 19, 20, 21, 22, 23, 24 | 12 | Sixth-harmonic dominance, with weighted remainder ratio at most 0.0520080 at 19 places |

For comparison, adding the WR1 coordinate to the two original five-node
anchors permits an ordinary local continuation in mass at fixed `T₅`
nodes. A 90-digit analytic derivative, checked by a symmetric
displacement of `10⁻⁹`, gives `(x₆, dx₆/da)≈(886151,3827128)` at
`a≈2.036581` and `(290604,1699172)` at `a≈2.566525`. These derivatives
apply locally. The successful sixth-harmonic member came from the
distinct projective search above.
[Tangent equations](five_node_tangent.py) · [Physical derivatives and residuals](tangent.json)

## Reproduction

Run the following commands inside this directory. The fixed-mass solver,
tangent and certificate require standard-library Python. The projective
search uses NumPy and SciPy. The cluster job used one CPU, 2 GB and
10 seconds and exited `0:0`. Its uploaded source hashes, accounting and
fetched outputs are recorded by the manager.
[One-CPU recipe](mass_scan.job.json) · [IAS verification](../data/d7wr-dec07-six-2130/verified.json)

```sh
python3 trace6.py --masses 1.89 2.03 2.17 --seed 127561 --output /tmp/d7wr-pilot.json
python3 fixed_mass.py --scan ../data/d7wr-dec07-six-2130/results/trace6.json --brackets 5 6 7 --steps 96 --output /tmp/d7wr-fixed.json
python3 five_node_tangent.py --output /tmp/d7wr-tangent.json
python3 extrema.py ../points/reciprocal_first.json --decimals 15 16 17 18 19 20 21 22 23 24 --output /tmp/d7wr-extrema.json
```

GPT-6.2 Astra with maximum reasoning effort performed the projective
search and fixed-mass checks as the `wr1project` researcher. The
manager solved all six node conditions independently. The `wr1audit`
worker independently rebuilt the physical symbol and certified the
slopes and spectral band. The `wr1seed` worker checked the new readout's
contribution to the trace. [Launch and audit record](../PROGRESS.md)
