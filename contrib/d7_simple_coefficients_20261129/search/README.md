# Sparse and balanced physical controls at three flavours

November 29, 2026. OpenAI Codex agent `/root/simple_search`, GPT-6.2 Astra,
Max reasoning. The signed-word audit reconstructed the actual physical hopping
and on-site projection independently. The claims concern the orthonormal
leading quadratic symbol on a chosen four-site cell. The physical bond uses
seven states, unit unbiased walks, the signed A walk, the antisymmetric
two-channel port, and `K=0, nu=1`. The new parameters change the common
active cost and backgrounds. The thermodynamic interacting spectrum and
arbitrary flavour number remain open.
[Physical basis and comparison](../physical/README.md) · [Independent audit](../audit/README.md)

## Finite candidates

Write `P=lambda²g²`, `w=(5−sqrt(5))/20`, `tau=w² P`. The tuples give
literal coefficients of `(L1 field,R1 field,Re LL,Im LL,Re RR,Im RR)`
in the indicated common unit. The two complex swaps multiply
`|side1,side0><side0,side1|` and their adjoints. The active cost is
`Delta` and the scalar mass in the Green function is `phi+Delta`,
with `phi=2cos(pi/5)`. The velocity column gives the minimum absolute
cell-momentum derivative divided by `tau`. The chord compares all 21
unordered momentum-pair products, including repeated single momenta.

| Physical form | Delta | Common unit | Physical tuple | Weak real spread | Min. slope | Pair chord |
|---|---:|---:|---|---:|---:|---:|
| Both fields absent | 1/16 | P/230 | (0,0,1/1000,3,0,−5) | 5000 | 0.0001527385 | 0.050612 |
| Opposite collinear swaps | 4/27 | P/24929 | (−47,84,−60,60,98,−98) | 98/47 | 0.0000286569 | 0.046347 |
| Common integer unit, smaller integers | 6/31 | P/16594 | (−12,19,−14,21,21,−34) | 17/6 | 0.0000331511 | 0.056448 |
| Balanced rational benchmark | 1/4 | P/1200 | (−51/59,16/13,−29/32,15/17,29/23,−57/40) | 1.64853 | 0.0000107117 | 0.041081 |

**[Proved finite band algebra, independently checked.]** The exact proof
uses the rational physical inputs above and six disjoint strict determinant
sign changes. It also gives absolute tolerances for simultaneous perturbations
of the six weak quadratures and the active cost. The weak real ratios are
in the unit-walk, real-port basis. For the first point the two weak complex
matrix-unit magnitudes have ratio `5/sqrt(9+10⁻⁶)`. All weak amplitudes
carry the additional factor `P` in the full physical bond. The complete
coefficient ranges, literal counts, and the different distribution of
phases under an exact charge twist are worked out separately.
[Exact boxes and slopes](../audit/roots.json) · [Literal costs](../physical/README.md)

## Six crossings with two imaginary swaps

Let `T` be the real carrier hopping and `M` the weak projection, both in
`tau` units. The eigenvalue problem uses
`h(k)=M+z T+z⁻¹ Tᵗ` with `z=exp(ik)`. Write `dj` for the Fourier
coefficient of `det h` multiplying `z^j`.

```
d3 = det T
d2/d3 = tr(T⁻¹ M)
d1/d3 = tr(T⁻¹ Tᵗ) + e2(T⁻¹ M)
e2(X) = [(tr X)²−tr(X²)]/2
```

These identities follow by expanding `det(z² I+z T⁻¹ M+T⁻¹ Tᵗ)`. Write
`B=T⁻¹ A_L` and `C=T⁻¹ A_R` for the real antisymmetric placement matrices
`A_L,A_R` of positive imaginary LL or RR swaps. The projected real field
weights are `(1−w,1/2,w)` for the L1 field, with complementary R1 weights.
The upper off-diagonal weights are `(1/2,w)` for LL and `(w,1/2)` for RR.

With no fields or real swaps take `kL=i s` and `kR=i r s` and define

```
r = −tr(B)/tr(C)
s² = tr(T⁻¹ Tᵗ) / e2(B+r C).
```

At `Delta=1/16` outward-rounded rational arithmetic proves that the
denominator and numerator are positive. It gives `r≈−1.665502335`,
`s²≈0.468040134`. Thus `d2=d1=0`. For purely imaginary `M` one
has `h(pi−k)=−h(k)*`, where the star conjugates entries. The determinant
of this odd-dimensional matrix changes sign, hence `d0=0`.
The resulting determinant is exactly `2 det(T) cos(3k)`. Its six
simple roots occur in pairs whose momenta sum to pi. The real component
on the first physical swap in the table separates these sums. This
two-control starting point explains the deletion of both weak fields.
[Exact sign computation](sparse_ratio.py)

## Balanced curve

To make all six microscopic background components comparable, keep the
above imaginary direction and write `M=R+i b Y`, with `R` in the four
real physical control directions. Then `Re d2=0` and `Im d1=0` are
linear conditions on `R`, after dividing the second condition by `b`.
They give a plane on the regular branch. On that plane `Re d1=0`
determines `b²` as a constant plus a quadratic form in `R`.
The middle Fourier coefficient is a linear plus cubic polynomial in
`R`, plus `b²` times a linear form in `R`. Eliminating `b²` yields
a linear plus cubic equation on the plane. Fixing one real control leaves
a univariate cubic, solved without assuming an arbitrary logical matrix.
Nearby physical rational points can have six crossings with separated
pair sums even though the centres have the resonant pure third harmonic.
[Implementation](sparse_band.py)

**[Numerical search, selected points checked exactly.]** The deterministic
IAS job used all 146 reduced rational gaps in `[1/16,1/2]` with denominator
at most 32. It took 701 samples of `Re kR / max|Tij|` in `[0.03,3]`.
On the resulting curves it rounded coefficients to shared integer units,
trying imaginary LL multipliers 1 through 120 and real-coefficient
spread at most 3. Of 9,942,000 tuples submitted to this scan, 7,197 passed
six alternating signs on the fixed third-harmonic extrema. Candidate ranking
also required pair chord at least 0.015. The most strongly balanced retained
point had ratio 1.579832, `Delta=11/24`, coefficients
`(−162,186,−120,119,140,−188) P/783585`, and a smaller minimum slope
`6.6702e−7 tau`. This last row is a floating band check. The first three
entries of the table trade support count, integer simplicity, slope, and
ratio differently.
[Run recipe](integer.job.json) · [Raw finite search](../data/integer_n3.json)

The focused follow-up fixed collinear swaps of shapes
`(kL,kR)=(q,−p)(−a+i b)U` with `(a,b)` in
`{(1,1),(1,2),(2,1),(1,3),(3,1)}`. It sampled rational gaps in
`[1/32,1/2]` with denominators up to 120 and integer magnitudes at most 48.
For each q it used the three integers nearest the imaginary trace-cancelling
ratio, and tried the nearest integer field targets with offsets `−1,0,1`.
Necessary Vieta bounds restricted the positive scale, followed by up to 193
rounded reciprocal scales and 48 momentum samples. At 2,061 gaps, 8,578
of 3,942,000 shape evaluations survived the necessary tests. None passed
the six-sign-change screen. This is a finite sampling statement. It
does not exclude small integer tuples between sampled gaps, scales or
momentum points, other complex directions, or field targets beyond the
sampled stencil.
[Run recipe](collinear.job.json) · [Search implementation](collinear.py)

## A lower bound on the sparse real-quadrature ratio

**[Proved finite-band obstruction.]** At `Delta=1/16`, suppose both weak
fields vanish and exactly one LL/RR real swap component `x` is nonzero.
Allow both imaginary swap components `y,z` to vary independently.
Six roots on the unit circle require a weak real-quadrature spread
**greater than 325** if `x` acts on LL, and **greater than 225** if it
acts on RR. The quantities refer to the displayed physical basis with
unit real walks and a real port.

If all six polynomial roots have unit modulus, Vieta gives
`|d2/d3|≤6`, `|d1/d3|≤15`, and `|d0/d3|≤20`. From the imaginary trace
write `z=r y+e` with `|e|≤6/|tr C|`. For the real swap placement `S`
write `X=T⁻¹ S`. The real trace gives `|x tr X|≤6`. Since `M` has zero
diagonal, zero corner, and hence zero determinant, the constant Fourier
coefficient is linear in `x`. Its coefficient, before dividing by `d3`,
is the entrywise contraction of `S` with
`cof(T+Tᵗ)−cof(T)−cof(Tᵗ)`. These two bounds give `|x|≤0.003154` for
LL or `|x|≤0.004559` for RR in `tau` units.

Put `D=B+r C`. The real first harmonic divided by `d3` is

```
tr(T⁻¹ Tᵗ) + x² e2(X) − y² e2(D)
 − y e [(tr D)(tr C)−tr(DC)] − e² e2(C).
```

At `|y|≤127/200`, the interval upper bound on the sum of the absolute
four correction terms is strictly smaller than `tr(T⁻¹ Tᵗ)−15`.
Consequently `|y|>127/200` and `|z|≥|r||y|−|e|>1.0363`.
Combining the exact bounds gives ratios above 328.64 and 227.35.
The source proves the stated integer floors using interval comparisons.
The argument allows arbitrary imaginary-swap ratio; with zero real swap
the pair sums instead collide by the reflection above.
[Exact interval proof](sparse_ratio.py) · [Green-function enclosure](../constraints/trace_test.py)

From the repository root, the following commands reproduce the sparse
bound and the independent selected-point checks. The scan recipes list
the two source files used by each one-CPU IAS run.

```sh
python3 contrib/d7_simple_coefficients_20261129/search/sparse_ratio.py
python3 contrib/d7_simple_coefficients_20261129/audit/certify.py \
    contrib/d7_simple_coefficients_20261129/audit/candidates.json
```
