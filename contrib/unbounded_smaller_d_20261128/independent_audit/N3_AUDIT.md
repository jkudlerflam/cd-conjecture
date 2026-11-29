# Independent three-flavour audit on the same seven physical states

2026-11-29 UTC (campaign date November 28 in America/New_York).
OpenAI Codex auditor `/root/independent_audit`, explicitly launched
`gpt-6-astra`, reasoning `max`. This is an independent agent check,
not human review. The first checkpoint's files remain unchanged.

**[Exact finite leading-band certificate; checked microscopic coefficient
matching.]** The seven-state construction extends from two to three
flavours using the **same physical operator support**, provided the
existing LL and RR swaps have independent complex coefficients. No
additional state or `|W R1><W R1|` projector is required. An independent
rational certificate gives six simple roots and separates all 21
unordered pair sums by chord **greater than 1/40**. The archived IAS
calculation matches the coefficients on all 64 two-cell payload states.

This uses six real weak controls, compared with four when the swaps
share one complex coefficient. It is not a pass for the matched-swap
subfamily. Nor do the two finite members establish arbitrary n,
nonzero-port ground-sector selection, or a microscopic CFT.

## Distinguish the control families

Keep the basis, antisymmetric port, signed A walk, B/W walks and
conversion in the [first audit](README.md). The three physical payload
bits occupy a four-site cell. Write

```
w=(5-sqrt(5))/20,
v_j^2=(w,1/2-w,1/2-w,w),
p=(1-w,1/2,w).
```

Projection of the actual diagonal fields and swaps on the normalized
clock ground code gives

```
diag M = mu (1,1,1) + eta p,
M_01 = (1/2) kappaL + w kappaR,
M_12 = w kappaL + (1/2) kappaR,
M_02 = 0.                                                (1)
```

The auditor recomputed these operators by acting on physical words in
all eight single-cell Fock states, including the imaginary swap parts.
The full-Fock projection residual is at most 4.45e-16. Thus (1) is a
physical control map, not a convenient logical matrix chosen without
a microscopic realization.

| Family | Weak real controls | Exact n=3 constraint | Audit status |
|---|---:|---|---|
| Matched complex swaps, kappaL=kappaR | 4 | Arithmetic diagonal; equal two upper off-diagonals; M02=0 | Exact constraint only; no pass or no-go established |
| Independent complex LL/RR swaps | 6 | Arithmetic diagonal; arbitrary two complex upper off-diagonals; M02=0 | The finite seed below passes |
| Add zeta `P_W tensor P_R1` | 7 | Every Hermitian tridiagonal 3 by 3 M | A genuinely added monomial; unused here |

For the matched family set `A=mu+eta/2`, `B=eta(1/2-w)`, and
`C=(1/2+w)kappa`. Its onsite matrix is

```
M=A I + B diag(1,0,-1)
    + C(|0><1|+|1><2|) + conj(C)(|1><0|+|2><1|).
```

Its three onsite eigenvalues are exactly
`A, A+sqrt(B^2+2|C|^2), A-sqrt(B^2+2|C|^2)`.
This does not constrain the complete Bloch eigenvalues in the same
way, and does not prove a band-count obstruction. Failed bounded
searches are not upgraded to a no-go. The present successful M has
unequal off-diagonals and cannot be assigned to that four-control family.

The extra WR1 projector would project to `diag(w,1/2-w,1/2-w)`.
It is a distinct diagonal bond term, despite adding no physical state.
It also acts on W but not A/B, so the exact zero-port active/W copy
identity would need a new allowance, for example an additional
`|t0 zeta|` in the charged-cell gap budget. The successful seed avoids
this extra hypothesis.

## Exact seed and its physical realization

Set the common scalar carrier mass to two:

```
Delta=2-2cos(pi/5)=.381966011250105...,
t0=lambda^2 w^2 g^2,
w^2=.0190983005625053... .
```

The auditor independently inverted the rational 16 by 16 pair-carrier
matrix. With x=R|3,0>, conversion projectors on vertices 0,1,2, and
`T_ij=-2 U_i^T R V_j`, it gives

```
T = [ -29114923/28749600000, -9838709/9583200000,  -5117509/9583200000
      -53812309/9583200000, -69800369/14374800000, -32305769/14374800000
      -205185509/9583200000,-187880969/14374800000,-69800369/14374800000 ].
```

Use the following **exact rational** matrix in units t0:

```
M = [ -.025212,       -.022573+.000002 i, 0
      -.022573-.000002 i, -.033668,        .012062+.000004 i
       0,              .012062-.000004 i, -.042124 ].        (2)
```

The decimals in (2) are terminating rationals, not truncated parameters.
Its diagonal is arithmetic. The exact physical controls are obtained
from (1):

```
eta=(M00-M22)/(1-2w),  mu=M11-eta/2,
kappaL=((1/2)M01-w M12)/(1/4-w^2),
kappaR=((1/2)M12-w M01)/(1/4-w^2).
```

Their approximate values are

```
mu     = -.04535390459113089
eta    =  .02337180918226179
kappaL = -.05609931600471558 + .000001936813789545187 i
kappaR =  .03962946959457919 + .000007464677834545607 i.
```

The independent physical projection reconstructs (2) to 6.94e-18.
The literal matrix units remain the same eleven off-diagonal conjugate
pairs (22 directed units) as at n=2. The change is two more independent
real coefficients, not fewer physical monomials.

## Six roots and the correct physical slopes

[audit_n3_controls.py](audit_n3_controls.py) builds, with exact Fraction
arithmetic, the determinant of

```
(1+q^2)M+(1+i q)^2 T+(1-i q)^2 T^T,  q=tan(k/2).
```

Its real polynomial has degree six. Six disjoint rational
sign-changing brackets exhaust that degree, hence all six roots are
real and simple; the nonzero leading coefficient excludes k=pi.
Rational enclosures of their unit-circle representatives then prove
every difference among their 21 unordered pair sums has chord greater
than 1/40. This was implemented independently of the author's
`exact_seed7_n3.py`, starting from the independent inverse above.

| k, approximate | Normalized physical eigenvalue slope, in units t0 |
|---:|---:|
| -2.317763064334788 | +4.2642814765e-6 |
| -1.577488946750065 | -1.7314115894e-6 |
| -.514714913853243 | +1.2289757271e-6 |
| +.502577442880332 | -1.2126651567e-6 |
| +1.485665502562905 | +1.9193951043e-6 |
| +2.421723979494860 | -5.9881700580e-6 |

All six crossings are in the **top** Bloch band; the other two eigenvalues
are negative at each root. Three channels need not mean one crossed
orbital band per channel. The numerical minimum pair chord is
.0342026297100574. The determinant of the actual orthonormal-code
3 by 3 matrix agrees with the independent polynomial to 2.25e-20.
No congruence eigenvalues are used as velocities. Momentum is in cell
units; converting group velocity to the microscopic site coordinate
multiplies these slopes by the cell length four.

The author's additional exact velocity lower bound was source-audited.
If `P(q)=(1+q^2)^3 det h(k)`, then at a root

```
|d(det h)/dk|=|P'(q)|/[2(1+q^2)^2],
|d epsilon_cross/dk| >= |d(det h)/dk| / ||h||^2.
```

The interval derivative and row/column norm bounds in that code are
valid in the physical metric and give a uniform root slope lower bound
1.6753471e-7 in units t0. That is a checked bound, not a claim that the
much larger congruence slopes are physical.

The author subsequently supplied a conservative independent six-control
box: mu, eta, Re/Im kappaL, and Re/Im kappaR each vary by at most 1e-13,
with the scalar carrier mass and T held fixed. The auditor independently
recomputed the determinant and bounds in
[audit_n3_robustness.py](audit_n3_robustness.py). The physical matrix
perturbation has norm at most 6epsilon. For Hermitian 3 by 3 H, Weyl's
eigenvalue bound and the product expansion give

```
|det(H+E)-det H| <= (||H||+||E||)^3-||H||^3.
```

The exact central determinant magnitude at every chosen bracket endpoint
is at least 2.94019839e-13; the perturbation bound is at most
3.88870638e-14. All six sign changes persist throughout the box.
Independent rational product-disc checks retain pair chord greater than
1/40 everywhere; the author's sharper .0296240989104 lower bound is
consistent and was source-audited. This is a **sufficient**, conservative
box, not a necessary tuning width. It does not vary mass/hopping or
include any higher-order finite-coupling correction.

## Generated onsite term: derived and tested, not presumed away

At order lambda^2 g^2 the common real carrier gives the same pair
resolvent R in all four A/B species blocks. For the same real point
source x, define

```
G^L_ij = x^T (Pi_i tensor I) R (Pi_j tensor I) x,
G^R_ij = x^T (I tensor Pi_i) R (I tensor Pi_j) x.
```

Because R is real symmetric, both G matrices are symmetric. The two
equal-magnitude opposite-species port channels supply the generated
onsite coefficients as `-(G_ij-G_ji)`, after the fermion
anticommutator constant is removed. They therefore cancel exactly.
This argument depends on the common real carrier and the stated port;
it does not transfer to the asymmetric d=8 candidate.

The manager's IAS run `uc28-a-d7-n3-20261128T2355Z`, job **17797354**,
independently constructed the literal physical two-cell matrices.
The auditor read the archived accounting, log, and numerical JSON:
**COMPLETED, exit 0:0, one CPU, 2 GB, one second elapsed**.
There are 9,216 states in the padded two-cell basis, 4,096 excited states,
and all 64 payload states. The exact symbol and the archived physical
coefficients agree after dividing by `w^2`.

| Archived check | Result |
|---|---:|
| Literal T/w^2 versus independent rational T | 1.05e-17 maximum error |
| Actual generated combined onsite matrix | 2.17e-19 maximum entry |
| Onsite norm-entry scale divided by max hopping | 5.31e-16 |
| Full 64-state K2 Gaussian residual | 4.34e-19 |
| Full 64-state K4 quartic reconstruction residual | 8.68e-19 |
| Maximum resolvent solve residual | 2.78e-17 |
| Physical background projections, all checked controls | 4.45e-16 maximum residual |
| Legal-sector leakage | Zero |

Thus the actual self-energy does not invalidate (2). Without the new
background matrix, the archived bare symbol has only two Fermi points;
the six-point result uses the physical controls explicitly.

The raw data are in
[data/d7_n3_pilot](../data/d7_n3_pilot/). The snapshot SHA-256 is
`a353d96247acbd11a8b7a8514205e7045b1d620e3e80b71fe44434fb20a78b15`.
[audit_n3_ias.py](audit_n3_ias.py) separately checks the archived status,
residuals, normalization and exact hopping; its saved output includes
the numerical result file hash. Unit input values `lambda=g=1` in that
derivative calculation do **not** define a finite-coupling CFT point.
The raw local-helper check also tests nonzero optional zeta, which
accounts for its one additional diagonal bond matrix unit. That helper
check is broader than the certified seed; the coefficient calculation
and the seed in (2) both have zeta=0.

## Simplicity, scope, and remaining work

After removing the common weak scale t0, the magnitudes of the four
literal weak coefficients `mu+eta`, `mu`, `kappaL`, `kappaR` have ratio
about **2.552**. In the explicitly stated real Hermitian basis of
diagonal fields and real/imaginary exchange quadratures, the largest to
smallest nonzero weak coefficient ratio is about **28,965**. The latter
records the small chiral components rather than hiding them in notation.
The constant components of the two diagonal projectors can be removed
by using `P_L1-I/7` and `P_R1-I/7`; their coefficients are unchanged.
There are no retained telescoping bond terms in this comparison.
These are weak-background ratios, not the ratio across the whole
microscopic Hamiltonian: the independent walk, conversion, port and
t0 scales still require a finite hierarchy. The small branch velocities
are a separate emergent scale, not additional microscopic coefficients.

The finite certificate is exact, but mass/hopping robustness beyond the
fixed-carrier box, finite-coupling momentum shifts, interactions relative to the small
velocities, and connected nonzero-port defect comparisons still need
quantitative budgets. The already audited zero-port selection argument
allows independent complex LL/RR swaps and applies with its stated norm
and compatible-ring hypotheses. No finite-port transfer is supplied here.

For arbitrary n, the same physical controls produce structured diagonal
and nearest-neighbour logical profiles. Two exact finite passes do not
prove that profile space supports 2n roots for every n. Nor does
nonresonance alone prove uniform thermodynamic matching or a unitary
compact CFT. These remain the explicit continuation targets.

## Reproduction

From the repository root, numpy/scipy for the small projection/band audit:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 \
  contrib/unbounded_smaller_d_20261128/independent_audit/audit_n3_controls.py
python3 contrib/unbounded_smaller_d_20261128/independent_audit/audit_n3_ias.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 \
  contrib/unbounded_smaller_d_20261128/independent_audit/audit_n3_robustness.py
```

The first script takes about .016 seconds and uses only the rational
16 by 16 inverse, the eight-state single-cell projection, and 3 by 3
Bloch matrices locally. The full two-cell 64-Fock calculation ran on IAS,
submitted and monitored by the manager. The auditor has no active jobs.
