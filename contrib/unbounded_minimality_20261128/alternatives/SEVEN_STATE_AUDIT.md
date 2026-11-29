# Independent audit of Team A's finite two-flavour seven-state seed

2026-11-28. **[Exact finite algebra reproduced independently; not an
arbitrary-n or microscopic CFT theorem.]** Author of this audit:
`/root/alternate_routes`, GPT-6 Astra / Max. Team B's dedicated auditor
`/root/independent_audit` separately reproduced the same decisive finite
symbol using a different matrix-polynomial calculation. No human review
is implied.

This checks the concrete sources
[literal bond](../../unbounded_smaller_d_20261128/compression_rules/bond7_chiral.py)
and [exact seed](../../unbounded_smaller_d_20261128/compression_rules/exact_seed7.py).
It supersedes neither the original d9/10 model nor the modified all-n d9
proof. Team A's d8 single-express trial is a separate model.

## Literal states and accessible controls

The physical alphabet is exactly

```
L0,L1,R0,R1,W,A,B.  (d=7)
```

A vacuum cell with two payload bits has the words `L* W R*` and three
head positions j=0,1,2. Its normalized unbiased clock vector is
`v=(1/2,1/sqrt(2),1/2)`. At every physical bond the new background moves
are

```
kappa [|L1,L0><L0,L1| + |R1,R0><R0,R1|] + h.c.,
```

and the background fields are `mu(N_L1+N_R1)+eta N_L1`. The coefficients
here are normalized logical coefficients; the actual microscopic added
coefficients are multiplied by the common physical weak scale

```
tau = lambda² g² |v_0 v_2|² = lambda² g²/16.
```

Complex kappa is implemented by the literal two-site moves and their
Hermitian conjugates; no logical operator is inserted by hand.

**[Proved, exact full-payload projection.]** On all four n=2 payload
states, not only on the one-particle sector,

```
P(N_L1+N_R1)P = n_1+n_2,
P N_L1 P      = (3/4)n_1+(1/4)n_2,
P[|L1,L0><L0,L1|+|R1,R0><R0,R1|]P = (1/2)c_1†c_2.
```

The third identity follows because both data sites are L only at clock
position 2, and both are R only at position 0; those probabilities sum
to 1/2. The physical directed move is `|01> -> |10>`, fixing the phase
of the upper logical off-diagonal. Thus the one-particle onsite matrix is

```
M = [[mu+3eta/4, kappa/2], [conj(kappa)/2, mu+eta/4]].
```

These four real controls span every Hermitian 2x2 M. In particular, the
imaginary field used below is a real physical option. The exact audit
enumerates the 12 vacuum words and recovers these operators on the full
four-state Fock code. Independently, every one of 1,078 four-site contexts
for the 22 directed nonzero transition types preserves each LR-pair
indicator, each cell boundary `B_i=[x_i is not L][x_(i+1) is not R]`,
total head number, and total charge. This verifies exact legal-sector
invariance; it does not by itself select that sector as the ground sector.

At general n the matched-swap field has only the form

```
M_ii       = mu+eta gamma_i,
M_(i,i+1)  = kappa b_i,
gamma_i    = sum_(j=i+1)^n |v_j|²,
b_i        = 1-|v_(i+1)|².
```

All further off-diagonals vanish. Thus the n=2 controllability statement
cannot be imported at arbitrary n. Four controls are not an arbitrary
Hermitian n-by-n matrix, but this dimension count also does not prohibit
a specially structured all-n symbol. The complementary
[Team B control audit](../restricted/TEAM_A_CONTROLS.md) treats independent
left/right swaps and the general-n distinction.

## Independent path-product calculation

Keep the inactive endpoint D_2. The scalar carrier has three vertices,
matrix `A=2I-adjacency(path_3)`, and the two-cell propagator is
`R=(A tensor I+I tensor A)^(-1)`, with source `|2,0>`.
Set `x=R|2,0>`, `U_i=(|i><i| tensor I)x`, and
`V_j=(I tensor |j><j|)x`, i,j=0,1. The proposed normalized hopping is
`T_ij=-2 U_i^T R V_j`.

Three exact rational linear solves, without importing any Team A code,
give

```
T = [[-4071/1404928, -1367/702464],
     [-12343/702464, -9/1024]].
```

The scalar-to-literal full two-cell Fock identity is separately checked
by Team A's auditor on 576 states in
[audit_d7_n2.json](../../unbounded_smaller_d_20261128/independent_audit/audit_d7_n2.json).
This Team B script independently reproduces the scalar expression and
the physical background projection, rather than claiming to have rerun
that entire microscopic Fock calculation.

Write `S=(T+T^T)/2`, `K=[[0,1],[-1,0]]` and `T=S+aK`. Exact values are

```
a      = 1/128,
det S  = -4302981/61681958912,
det T  = -538213/61681958912,
rho²   = a²/(-det S) = 3764768/4302981 in (0,1).
```

S is indefinite, as expected for this reflection geometry. Let
`m=1/5`, `r=2/3`, `x0=(1-rho²)m`, and choose epsilon>0 by

```
epsilon² = 4[rho²+(1-rho²)(r²-rho² m²)].
M0 = epsilon |S| - 2x0 S,
|S| = [(tr S)S - 2(det S)I]/sqrt((tr S)²-4det S).
```

The last expression follows directly by evaluating the polynomial on
S's one positive and one negative eigenvalue. Hence it is the actual
positive matrix absolute value, not entrywise absolute value.

For `h0(k)=M0+T exp(ik)+T^T exp(-ik)`, direct 2x2 determinant algebra gives

```
det h0(k) = C[r²-(cos k-m)²],  C=-4 det T>0.
```

Its four simple roots have `cos k=-7/15,13/15`. The trace is strictly
positive: `tr S<0`, `x0>0`, and the exact inequality
`epsilon²[(tr S)²-4det S]>4(tr S)²` gives a uniform positive lower bound.
Thus the second eigenvalue is nonzero at each root. All roots are still
reciprocal, so different opposite pairs have equal sum zero.

## Chiral background swap: a certified finite nonresonant symbol

Use the allowed physical complex swap to add `i delta K` to M0:

```
M_delta = M0 + i delta K,
kappa = 2(M0_12+i delta),   delta=1/10000.
```

The determinant has the especially simple exact form

```
D_delta(k) = C[r²-(cos k-1/5)²] - (delta/32) sin k - delta².
```

This follows by replacing the off-diagonal imaginary coefficient
`2 a sin k` by `2 a sin k+delta`, so the determinant changes by
`-4a delta sin k-delta²`. No fitted phase or adjustable logical flux
is assumed.

For q=tan(k/2), multiplying D by `(1+q²)²` gives a rational quartic.
The independent script isolates four sign-changing rational intervals;
because the polynomial has degree four and a nonzero leading coefficient,
these are exactly four distinct simple real roots and there is no root
at k=pi. Approximate angles are

```
-2.11939785325346, -0.46083331817357,
 0.59594867844476,  1.98428249298240.
```

Rational rectangle bounds for
`z(q)=(1-q²+2iq)/(1+q²)` and all ten unordered products `z_i z_j`
then certify every one of the 45 pair-product distances is **greater
than 1/4**. Repeated-point pairs are included. This is a complete exact
certificate of distinct pair sums modulo 2pi for this finite leading
symbol, not a floating grid scan. The conservative numerical value of
the smallest rectangular lower bound is about 0.264830762929.

As a separate analytic check, implicit differentiation at delta=0 gives
opposite-pair sum derivatives `+/-4a/(Cr)`; their difference is

```
8a/(Cr) = 1445670912/538213 != 0.
```

So the chiral swap removes the reciprocal collision already to first
order. It is not necessary to suppose that every reciprocal interacting
seed is stable.

## What this supports, and what is still open

This is a concrete route below nine physical states for a **finite
two-flavour leading-band seed**. It defeats the inference that deleting
the express rail necessarily prevents all multimode spectra. It does
not establish unbounded c at d=7, a new microscopic c=2 theorem, or a
counterexample to the c-d conjecture.

The reciprocal seed and chiral seed have different infrared hypotheses.
Team A's fourth-order numerical diagnostic for the reciprocal seed gives
`D-Y≈-0.664`, outside the quoted sufficient irrelevant basin. That is a
failed sufficient RG test, not a proof of a gap. The chiral seed instead
uses momentum separation to suppress those resonant transfers; the
separation of the **dressed** Fermi points must still be controlled.

Remaining steps include a finite-coupling sector-selection statement
with these background terms, volume-uniform elimination of clocks and
carriers, bounds on generated interactions and changes in Fermi points,
and unitary compact-CFT identification. Fixed finite-cell continuity
alone does not supply any of those thermodynamic conclusions. The large-n
control problem is separate: a finite n=2 certificate cannot prove
unboundedness, and neither this audit nor a negative fixed-parameter
scan proves a dimension lower bound.

Reproduce from repository root:

```sh
python3 contrib/unbounded_minimality_20261128/alternatives/seven_state_checks.py
```

The recorded run used Python standard-library rational arithmetic, took
about 0.007 seconds, and launched no cluster job. The comparison reads
the owned [input snapshot](inputs/team_a_exact_seed7_snapshot.json), so
reproduction does not depend on an evolving peer file. Source and compared
artifact SHA-256 hashes, the original source path, exact T, root intervals,
and projection checks are in [seven_state_checks.json](seven_state_checks.json).
