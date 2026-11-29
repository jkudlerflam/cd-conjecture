# Exact assumptions, evidence and audit status

2026-11-28. No independent human review is implied.

## Focused three-cell follow-up

| Claim | Exact scope | Status and check |
|---|---|---|
| Complete connected K4 factorization | Fixed finite n, finite g, positive local clock/charged gaps, actual nearest-neighbour pair port and Hermitian direct-rotation frame | **[Proved, checked]** C=Tr(Rv){Be,Bf}+{Ae,Bf}/2+{Af,Be}/2; independent wave-operator and pair-factor reproductions |
| Improved full connected bound | Same hypotheses, pair gap G and clock gap delta | **[Proved, checked]** Norm<=8zeta^2[n/(delta G^2)+1/G^3]; no system-size dependence |
| M3 order-four completeness | Actual WW<->charged-charged kinematics, n>=1; actual L1 readout and field-square multiplicity | **[Proved, checked]** No triangle order3 or extra three-edge order 4 term; first allowed three-edge order 6. Actual n=1 sixth-order numerical witness is separate from n=2 |
| Finite 64-state code isolation at diagnostic point | n2,M3,even charged-head sector only; q=.5,w=.8,D1,Delta.5,g.1,td.01,chi2.5e-9,lambda.1/.05 | **[Proved, checked]** Rational carrier positivity, H0gap>=.6, port norm sqrt(2); no thermodynamic/sector-selection transfer |
| Complete K4 explains literal M3 mismatch | Accepted polished IAS job 17797422, exact same coefficients, full physical tensor basis and own-vacuum scalar subtraction | **[Numerical, independently reproduced]** K2+K4 residuals 5.93e-14 and 1.03e-15; both below the declared numerical floor, so no resolved K6 claim |

The first M3 run 17797377 is rejected for the canonical comparison because
its returned eigenvectors were insufficiently orthonormal. Small individual
eigenpair residuals did not establish a valid canonical matrix. Full
periodic-CAR quartic/higher pieces also contain wrapping parity strings;
only open local decompositions are used for bulk interaction norms.
The complete scope and next calculation are in [THREE_CELL_CHECKPOINT.md](THREE_CELL_CHECKPOINT.md).

## Initial checkpoint

| Claim | Assumptions and scope | Status | Audit |
|---|---|---|---|
| Relative endpoint-source control | Finite n>=1, biased W clock, 0<q<=1/4, arbitrary finite nonnegative threshold fields, unlike neighbouring bit profiles | **[Proved, checked]** Explicit polynomial B_i bounds and integrated visibility control | Independently derived currents and finite-field clock reconstruction |
| Improved full mixed fourth-order coefficient | Selected code; Delta=3,w<=1/2,D>0,|g|,|t_d|<=1/4; actual F=chi sum N_L1; G>=3; prior Hermitian frame | **[Proved, checked]** B_mix=8n|chi|zeta/G^2+4zeta|chi|B_sum/G | Auditor checks full-code source orthogonality, unlike-word signs, finite-g independence and all four mixed terms |
| Relative Gaussian covariance bound | V0>0 commuting with J; actual real symmetric E; eta=norm(V0^-1/2 E V0^-1/2)<1 | **[Proved, checked]** Spectrum G between sqrt((1-eta)/(1+eta)) and reciprocal | Independent Riccati proof, sharp two-branch example, numerical matrix checks |
| All higher integer vertices have dimension>=5/2 | Same Gaussian hypothesis, eta<=11/61, squared integer-vector norm>=6 | **[Proved, checked]**, for the supplied Gaussian theory | Independent exact threshold and covariance proof |
| Static momentum protection | C1 Hermitian static symbol/correction, slope, gap, derivative and complementary-spectrum assumptions in MOMENTUM_BUDGET.md | **[Proved, checked]**, conditional on actual self-energy bounds | Auditor supplies epsilon0<Delta/2 isolation correction |
| Nonzero generated conversion/readout quartet | n=2,q=.21,w=.4,D=8,Delta=3,t_d=.000015625,epsilon=1e-8; physical leading-band root vectors | **[Numerical]** Complete literal K24 and readout projection; no interval certificate | Independent clock/carrier reconstruction and full CAR reproduction of readout; conversion checked against independent quadratic formula |
| Finite-g and first-order Hartree-Fock at Team D's point | n=2,q=.5,w=.8,D=1,Delta=.5,g=.1,t_d=.01,chi=2.5e-9; frozen invariant sector, field once per cell | **[Numerical]** Full local K2; vacuum-Fock extraction and one-pass filled-sea contraction | Independent chiral projection and Gaussian-density-matrix commutator check; quadrature convergence |
| Microscopic unitary compact c=n CFT | Requires exact low-energy integration and all-scale RG, with dressed momenta and fixed microscopic coefficients | **Open; not asserted** | No finite-order or Hartree-Fock calculation substitutes for this |

The prior all-n leading-band and compatible-ring sector theorems retain
their own hypotheses. Team D's q=.5,w=.8,Delta=.5 point inherits no selector
guarantee. The D=8 leading-band point has an allowed selector, but g=.13
is only a coefficient-test value. A smaller g=1e-4 retains the four roots
in the numerically computed finite-g vacuum symbol; this is still not an
interacting CFT certificate. A separate sufficient finite-order budget is
saved in matching/common_couplings.json.

## Failed routes and corrected shortcuts

- The old D=2,t_d=.08 coefficient point does not supply four roots at the
  tested readouts. It remains a coefficient test, not an IR member.
- Small forward coupling alone does not control quadratic or filled-sea
  self-energy shifts. At D=8,g=.13 the vacuum-extracted quadratic loses
  four unit-circle roots; filled-sea contractions can cancel much of this
  shift, so this is not a proved physical instability.
- Large individual Hartree-Fock shifts can largely cancel in a pair sum.
  Failure of a conservative maximum-shift budget is not a closed gap.
  Repeated-pair margins can be stricter than actual marginal-quartic
  cutoffs; the channel table keeps this distinction explicit.
- A one-cell readout added to every edge and summed overcounts the field.
  Final calculations extract field-free K2 and add chi diag(gamma) once;
  preliminary doubled-field roots were discarded.
- Same-word zeta(h) cannot replace v_n(left word)v_0(right word).
  Separate endpoint bounds are included in the proof.
- Neither an extensive global norm, a projected residual nor an assumed
  globally isolated code band supplies exact thermodynamic IR control.
  The full auxiliary residual and higher connected terms remain.

At each finite n the coefficients are fixed before length grows. No
uniform-in-n velocity lower bound, encoded-dimension substitution, mobile
Q-field transfer or extra central charge from frozen vacua is used.
