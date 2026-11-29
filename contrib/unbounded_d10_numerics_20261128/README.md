# A sharper balanced-defect bound and N14 mobile response

2026-11-28. **[Proved with rational certificates; independently agent-checked; finite-size numerics.]** Team E studies the corrected ORIGINAL markerless d=10 mobile model. No modified d=9 clock/readout is imported. The microscopic bond remains Hermitian, one-site translation invariant and nearest neighbour, with coefficients fixed before physical length tends to infinity. No physical states, terms or controls are added; the existing coefficient hierarchy is unchanged.

## New balanced-defect result

At the exact original selector `nu10=2 cos(pi/11)+10[cos(pi/10)-cos(pi/12)]`, zero port and field, compare `(10,10)` with `(9,11)` inside unchanged length-10 bulk. For every compatible ring N divisible by 10, N>=20, put

```
T_N = G_00,
G_ij = <(A_i-alpha)Omega,(H_ch-E_ch)^(-1)_perp(A_j-alpha)Omega>,
Delta = epsilon9+epsilon11-2epsilon10 = 0.004007209289545842... .
```

Let `Delta E_res(J)` be the first-order difference plus the exact second coefficient in the eta interpolation defined in [theory/RESULT.md](theory/RESULT.md). It keeps the actual quantum clock denominators `omega+J alpha delta_r`. Rational interval certificates prove

```
Delta E_res(J) >= J alpha_N Delta - 0.011 J^2 T_N,
Delta E_res''(J) >= -0.022 T_N,                 every J>0.
```

At static second order the constant improves to 0.0107. The full formulas retain a **nonnegative exterior cross contribution**: all ten coefficients are certified positive. Unchanged clocks cancel exactly. Thus this one-sided balanced bound needs a local-susceptibility upper bound, with no upper bound on the period-10 harmonics.

The proof covers every momentum and every x=J alpha/omega>=0, including the infinite tail. The auditor separately recertified all 781 accepted x boxes with exact fractions, reconstructed the elementary sources, and checked all 27 clock mode/gap pairings. [Audit](audit/AUDIT.md).

**The microscopic selector remains open.** A uniform T_N bound and a connected eta>=3 relative remainder at eta=1 are both missing. This is a theorem for the defined second cumulant, not the full energy. Favorable balanced-source signs have not been transferred to head-number patches.

## Half-occupancy response

The exact free vacancy bath at N=V has physical length L=2N. Compact combinatorial ranking and an analytic positive ground vector avoid a Python state dictionary and a ground-state Krylov basis. IAS reproduced N10, completed N12, and then completed a measured N14 continuation with no nonzero-q particle-hole truncation. Values below have units 1/t; t=1. The momentum q1=2pi/N changes with N, while pi is fixed.

| N=V | gap states | gamma(0) | gamma(q1) | gamma(pi) | local T_N |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 35 | 0.02453690463 | 0.09627416362 | 0.09282227086 | 0.07747687568 |
| 6 | 462 | 0.02497253515 | 0.09977669833 | 0.09346366132 | 0.08483382543 |
| 8 | 6,435 | 0.02512405350 | 0.10137895627 | 0.09368862638 | 0.08845364047 |
| 10 | 92,378 | 0.02519402286 | 0.10220945174 | 0.09379382076 | 0.09059470494 |
| 12 | 1,352,078 | 0.02523198842 | 0.10268929842 | 0.09385138834 | 0.09200601294 |
| 14 | 20,058,300 | 0.02525486606 | 0.10299015647 | 0.09388627345 | 0.09300515165 |

N4/N6 were independently recomputed; N8 is the prior saved response. N10/N12/N14 are new IAS runs. N10 agrees with the prior all-q table within 2.33e-14. New ground residuals are 4.43e-15 and 7.66e-15; true relative response residuals are 7.29e-13 and 7.37e-13. Tightening CG tolerance from 1e-9 to 1e-12 changes any gamma by at most 2.98e-11 and 3.49e-11. These are floating diagnostics, not interval-certified observables.

N12 used 6.69 solver seconds and 625,856,512 bytes peak RSS on one IAS CPU. Those two allocations completed exit 0:0. [RUNS.md](RUNS.md) links frozen sources, allocation records, raw output and hashes. The independent compact-builder audit checks nine tiny cases entry by entry; complete N4/N6 determinant sums agree within 3.9e-16.

Canonical q=0 differs from q->0. N12 has no exact period-10 harmonics; N10 cannot contain the actual balanced patch plus exterior. These points imply neither a uniform T_N bound nor an interacting selector margin. The coordinator explicitly requested N14 after reviewing the N10/N12 costs. It completed on one CPU in 245.88 solver seconds (249 allocated seconds), with 9.03 GB peak RSS under a 24 GB cap. Its ground residual is 1.01e-14, true relative response residual 8.51e-13, and maximum gamma change after tightening tolerance 1.42e-11. The frozen solver is unchanged. N14 also lacks period-10 harmonics. All three jobs are complete and fetched; no job remains active.

## Exact finite-J diagnostic

For smaller literal vacuum words `(3,3)` and `(2,4)` at N=V=6 and the same nu10, direct full contact-clock diagonalization (at most 4,158 states) gives:

| J/t | exact energy difference/t | exact minus second-cumulant prediction |
| ---: | ---: | ---: |
| .025 | .001534627679 | 3.25e-8 |
| .05 | .003059813235 | 2.52e-7 |
| .1 | .006081946224 | 1.90e-6 |
| .2 | .012013156976 | 1.37e-5 |

These are small-clock diagnostics, not the n=9 target patch. The higher-cumulant remainder is nonzero; no uniform remainder constant is inferred. Eigenpair residuals are at most 3.29e-13. [Raw audit](audit/independent_checks.json).

## A checked route toward compatible larger baths

An exact Cauchy–Binet identity plus a roots-of-unity filter replaces the complete Bethe-subset heat-kernel sum at each q by L determinants of size N. Its time integral is the contact susceptibility. A polynomial-size minimum-energy recurrence also supplies finite-sector gaps and the positive tail bound K_q(T)/delta_q. [Derivation and limitations](theory/HEAT_KERNEL.md).

Independent N4/N6 checks verify the formula and finite-sector gaps. Short-time integration plus the explicitly enumerated tiny-spectrum tail agrees with the independent susceptibilities within 8.61e-15. Naive double precision fails at long imaginary time: at N6,q=pi,tau=16, a true kernel about 1.43e-17 has an absolute error about 4.2e-5. Separate 50/80-digit checks repair selected tiny cases. These results identify the precision problem; no stable N20 susceptibility integral is claimed.

## Reproduction and attribution

The [source certificate](theory/source_certificate.py), [independent rational audit](audit/certificate_audit.py) and [artifact verifier](verify_results.py) use only the standard library. Other scripts use numpy/scipy. The source certificate takes about five seconds; independent rational recertification about nine seconds. Tiny audits used `/private/tmp/quartet-20261125-venv/bin/python`; sustained many-body work ran on IAS. Commands are in [compute/README.md](compute/README.md) and [audit/AUDIT.md](audit/AUDIT.md).

One manager, two researchers and an independent auditor were explicitly launched as GPT-6 Astra / Max; actual IDs are in [PROGRESS.md](PROGRESS.md). Agent auditing is not human review. [CLAIMS.md](CLAIMS.md) separates proof, numerics and open problems; [INTERFACE.md](INTERFACE.md) gives reusable results. No microscopic compact unitary Virasoro CFT or unbounded-c theorem follows.
