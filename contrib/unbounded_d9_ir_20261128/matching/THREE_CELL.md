# Full-Fock three-cell fourth-order comparison

2026-11-29 UTC. **[Exact finite-order identities; numerical IAS-data
postprocessing; no thermodynamic/CFT conclusion.]** Researcher
`/root/matching`, `gpt-6-astra`, reasoning `max`. Team D ran the literal
microscopic problem; this contribution processes its saved small matrices
and the channels agent's exact connected-coefficient formula. No duplicate
cluster job or many-body solve was launched.

## Fixed model, frame and data

Use the same two Hamiltonians at every size:

```
n=2, microscopic d=9, q=.5, w=.8, D=1, Delta=.5,
g=.1, td=.01, chi=2.5e-9, hL=lambda^2 chi,
lambda=.1 or .05, phiA=pi/4, phiB=0, psiA=pi, psiB=pi/2.
```

The three-cell periodic sector has physical length nine, 84,672 literal
even-token states and all 64 logical Fock states. The coefficients and
phases are held fixed. This accessible point is outside the hypotheses
of the previous all-n sector-selector theorem. It is an exactly invariant
sector test, not a global ground-sector or central-charge measurement.

The accepted literal data are IAS job **17797422**, run
`uc28-d-m3-polished-20261129t0003`: completed, exit `0:0`, one CPU,
4 GB, elapsed 82 seconds. The copied raw data, accounting and snapshot
provenance are under `threecell_inputs/polished_job17797422/`; the exact
input hashes are in `threecell_budget.json`. Both couplings use the
positive-overlap polar frame against the same orthonormal physical code.

The first run, **17797377**, is retained as rejected input provenance.
Its nearly degenerate sparse eigenvectors had Gram errors as large as
`6.59e-5` and `5.34e-4`. A unitary polar matrix alone does not repair this
nonorthonormal eigenbasis. The accepted run performs QR and Hermitian
Rayleigh-Ritz on every requested low eigenspace plus its extra auxiliary
vector before trimming. Its final low-basis Gram errors are below
`3.22e-13`. `threecell_budget.py` rejects the old raw record explicitly;
the reason is saved in `threecell_rejected_raw_audit.json`.

## Complete fourth coefficient without a large inverse

The channels agent's [connected coefficient](../channels/CONNECTED_FOURTH.md)
uses only the actual finite-g two-cell matrices

\[
B=PVRVP,\qquad A=PVR^2VP.
\]

Put `alpha=v0 vn`, `Rv=(Hv-ev)^+`, and
`r=(Rv)_(0,n)/alpha=-Tr Rv`. For two consecutive oriented edges,

\[
C_{ef}=-r\{B_e,B_f\}
       +\tfrac12\{A_e,B_f\}+\tfrac12\{A_f,B_e\}.
\tag{1}
\]

An independent way to see the reduction is to set `X_e=R V_e P`.
Its two charged heads occupy exactly edge `e`; a distinct edge has mixed
W/charged endpoints, so `V_f X_e=0` for `f!=e`. The return vector is
`V_e X_e=|n,0> B_e/alpha`, with the spectator clock in `v`. Contracting
two such returns projects the two outer clocks to `v`, leaving precisely
`alpha (Rv)_(0,n)/alpha^2=r` on the shared clock. The folded normalization
terms give the two anticommutators in (1). Scalar parts of `A` and `B`
must remain in these products; subtract scalars only from the completed
coefficient when making the within-sector energy comparison.

The full ring `K4` sums the three edge port terms, the three mixed
readout edge terms, one field-square term per cell, and all three
consecutive-edge terms (1). Spectator field terms cancel the folded
normalization pieces; there is no extra three-cell mixed term. Odd port
orders vanish by charged-head grading. On this M3 triangle, every
returning four-port word uses either one edge four times or two edges
twice each, so no additional three-edge winding term occurs at order
four. Sixth-order ring terms have separate small-ring scope.

This avoids a factorization or inversion of the 84,672-dimensional matrix.
The n=2 result is computed from one 2448-state pair solve and 16/64-dimensional
matrix products. The channels agent independently checked the same formula
against the full literal n=1 three-cell coefficient, including a visible
readout, to `2.2e-18` in the complete fourth-order matrix. The dedicated
auditor independently derived the endpoint/trace reduction.

## Actual finite-coupling error relative to physical slow slopes

Let `C(X)=X-X_00 I` subtract each matrix's own vacuum scalar. This map
is linear and satisfies `||C(X)||<=2||X||`. The following comparisons use
the full 64-by-64 matrices, not selected occupations or individual
eigenvalues. `K2` is the exact-in-g, 80-digit local coefficient, scalar
subtracted before conversion to complex128 and embedded with physical
tensor-product boundary conventions. The field is added once per cell.

The slow physical cell velocity is

\[
v_{\min}(\lambda)=\lambda^2(4.73713794675\times10^{-9}).
\]

It comes from normalized physical Bloch vectors of the finite-g
vacuum-extracted quadratic symbol. It is not a congruence eigenvalue or
an asserted interacting velocity.

| Quantity | lambda=.1 | lambda=.05 |
|---|---:|---:|
| `||Hc-lambda² K2c||` | `1.90780329e-11` | `1.18960846e-12` |
| Previous error / slow physical speed | `.40273332` | `.10044955` |
| `||Hc-lambda² K2c-lambda⁴ K4c||` | `5.92518509e-14` | `1.02578173e-15` |
| Remaining error / slow physical speed | `.00125079` | `.0000866162` |
| Remaining error / `lambda⁶` | `5.92518509e-8` | `6.56500305e-8` |
| Largest eigenpair residual | `9.98339541e-15` | `9.31111004e-15` |
| Smallest adjacent literal level gap | `3.30343283e-13` | `8.24894081e-14` |

The complete fourth coefficient has centered ring norm
`1.90188907554e-7`. Its connected three-edge-position sum has centered
norm `7.33981909219e-8`; it is a material part of the fourth-order
correction. This directly tests an actually generated connected term.

Including the actual `K4` accounts for the resolved second-order mismatch.
The residual values in the fourth row **do not establish a controlled
sixth-order bound**: both are below Team D's declared `100*max_residual`
comparison floor, by factors `0.05935` and `0.00110`. The smaller-coupling
residual is below even the largest single eigenpair residual. The apparent
sixth-power scaling is therefore only a consistency observation. The
floor itself is an empirical numerical criterion, not an interval
certificate for the canonical effective matrix or the analytic bond.

The cyclic full-Fock quartic and higher-degree pieces in a linear CAR
ordering can each exceed the full matrix norm because they contain
compensating Jordan-Wigner boundary strings. They are not separate bulk
interaction estimates. This is why the comparison above retains every
Fock sector and compares complete matrices.

## Ring norm versus a volume-independent local budget

The small ring norm does not by itself bound a thermodynamic interaction
norm. The explicit edge/triple/site decomposition does. At this fixed
point, the channels calculation gives the unweighted local bound

\[
\|\Phi_4\|_0\le
2\|C(K_{4,\mathrm{edge}}^{port}+\chi K_{4,\mathrm{edge}}^{mixed})\|
+3\|C(C_{012})\|+\|\chi^2K_{4,\mathrm{site}}^{field}\|
=3.45539258829\times10^{-7}.
\tag{2}
\]

The factors two and three count intervals containing a fixed cell.
The corresponding `lambda⁴` operator bound divided by the slow physical
speed is `.7294262` at `.1` and `.1823566` at `.05`, independent of cell
count. This is a full-Fock **unweighted local operator** bound. It is not
yet a fully projected chiral coefficient bound or an all-order residual
estimate. The clock-mediated readout distortion is included in (2).

## Richardson extraction and its uncertainty

For one fixed finite cluster in the same polar frame, write

\[
H_c(\lambda)=\lambda^2K_{2c}+\lambda^4K_{4c}
 +\lambda^6K_{6c}+\lambda^8K_{8c}+\cdots,
\quad R_\lambda={H_c(\lambda)-\lambda^2K_{2c}\over\lambda^4}.
\]

Then

\[
\widehat K_4={4R_{\lambda/2}-R_\lambda\over3}
=K_{4c}-{\lambda^4\over4}K_{8c}+\cdots,
\]

\[
\widehat K_6={4(R_\lambda-R_{\lambda/2})\over3\lambda^2}
=K_{6c}+{5\lambda^2\over4}K_{8c}+\cdots.
\tag{3}
\]

These operations must be performed on aligned matrices, not on their
norms. The accepted data give

```
||K4hat|| = 1.90189694490e-7
||K4hat-K4_exact|| = 3.07042161391e-11
||K6hat|| = 5.95981827317e-8.
```

If the **centered matrix** input errors at lambda and lambda/2 are
`e_large,e_small`, and the `K2c` error is `e2`, error propagation alone gives

\[
\epsilon(\widehat K_4)\le
{e_{large}+64e_{small}\over3\lambda^4}+{5e_2\over\lambda^2},
\]

\[
\epsilon(\widehat K_6)\le
{4(e_{large}+16e_{small})\over3\lambda^6}+{4e_2\over\lambda^4}.
\tag{4}
\]

For raw matrix error bounds, first multiply each by at most two for
vacuum centering. A measured eigenpair residual is not automatically
the raw canonical-matrix error hypothesized here. Even using one times
each maximum eigenpair residual as that hypothesis, (4) allows a K6
input error of `4.24e-7`, larger than the K6 estimator. Using 100 times
the residual gives `4.24e-5`. The JSON records this conditional arithmetic
without turning these residual multiples into proven error bounds.

Two lambda values also provide no upper bound on `K8` or higher terms.
For example, if one separately proves an `O(lambda⁸)` remainder bounded
by `C8 lambda⁸`, its contribution to the K4 estimator is at most
`(5/12) C8 lambda⁴`; the K6 estimator receives at most
`(17/12) C8 lambda²`. Such a `C8` bound is not supplied by the observed
ratio. The exact small-matrix K4 formula is therefore materially stronger
than attempting to infer K4 solely from two noisy finite-coupling values.

## Resolved forward-reference discrepancy

Team D's `.03666752976` and our `.03440320964` are both reproduced by
`reference_projection_check.py` using the same high-precision finite-g
quartic tensor. The former projects onto the leading `g²` roots/vectors;
the latter uses the finite-g vacuum-quadratic roots/vectors and their
physical slopes. This is a reference change, not a factor or chirality
normalization discrepancy. Neither number includes the complete fourth
order or filled-sea corrections.

## Reproduction and next discriminator

```sh
python contrib/unbounded_d9_ir_20261128/matching/threecell_budget.py \
  --input-dir contrib/unbounded_d9_ir_20261128/matching/threecell_inputs/polished_job17797422 \
  --exact-k4 contrib/unbounded_d9_ir_20261128/channels/connected_fourth_matrices.npz
python contrib/unbounded_d9_ir_20261128/matching/reference_projection_check.py
```

Only small saved matrices are processed; each command takes under a
second in the available NumPy/SciPy environment. The postprocessor checks
physical parameters, phases, field rule, code dimension, accounting,
polished basis and frame before comparing operators. It hashes all
numerical inputs, including the exact K4 archive.

The next discriminating calculation is a precision-controlled residual
check against the now explicit K2+K4 operator, or a larger invariant-sector
test at the same coefficients with an identified resolvable observable.
Another smaller lambda in ordinary double precision would make the
sixth-order signal harder to resolve. The missing thermodynamic result
remains exact low-energy matching and all-scale IR control, including
dressed momenta, higher connected operators and auxiliary remainders.
