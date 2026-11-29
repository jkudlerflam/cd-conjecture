# Full-Fock coefficients and reference-sea matching

2026-11-28. **[Numerical; finite-order scope.]** The corrected IAS precision
run `uc28-d-precision-v2-20261128t2356`, job 17797361, completed in 13
seconds. It evaluated both fixed coefficient points at 60 and 80 decimal
digits, then compared the complete pair K2 to the literal implementation.
The raw outputs are retained by the manager. No central charge is inferred.

## Exact-in-g pair coefficient and numerical precision

`port2_mp.py` reconstructs the literal charged-cell rules independently,
diagonalizes their charge sectors, and forms the two-cell Kronecker-sum
resolvent. The source is the actual clock amplitude v_0 v_n times the
two physical port channels. All 16 payload Fock states are retained.
Scalar and normal-ordering subtraction happen in arbitrary precision.

| Quantity, per lambda squared | Resolvable point | Team C point |
|---|---:|---:|
| q,w,D,Delta,g,t_d | .5,.8,1,.5,.1,.01 | .21,.4,8,3,.13,.000015625 |
| Physical source visibility zeta | .0233500114351 | .00162585081753 |
| Charged single-cell gap, exact in g | .366206124672 | 3.36562405632 |
| Quartic operator norm | 5.78263347e-9 | 6.03346461e-16 |
| Higher-Fock operator norm | 1.45370312e-13 | 1.11205446e-26 |
| Complete nonquadratic pair norm | 5.78264801e-9 | 6.03346461e-16 |
| Leading smallest physical slope | 4.41152717e-9 | 1.34800389e-18 |

The worst 60/80-digit relative difference among scalar-subtracted
components is 2.09e-38 (the smallest Team C higher-body component).
The complete K2 differs from the separate double-precision literal matrix
by 6.42e-17 and 8.41e-19 respectively, about 5.24e-15 and 4.13e-15
relative to the full scalar-dominated matrix. That comparison validates
the literal link; precision agreement validates resolving the much
smaller nonscalar pieces. Neither number is an interval bound.

## A normal-ordering pitfall and its controlled diagnostic

At the Team C point the exact-in-g **empty-vacuum one-body component**
has only two unit-circle roots; the other polynomial radii are 412.2638
and .00242563. Its positive onsite shift is approximately 3.014e-16,
hundreds of times the intended slow velocity scale. This rules out
silently replacing the finite-g operator by its leading g-squared
one-body matrix in that normal-ordering frame.

It does not establish loss of the interacting modes. The same full Fock
operator has a dominant attractive onsite quartic
U_(23,23)=-6.03346461e-16 on the right logical cell. Its half-density
contraction is about -3.017e-16 per flavour and cancels the large
empty-vacuum shift. Discarding this quartic would therefore produce a
misleading root diagnosis.

For

    H4 = sum_(i<j,k<l) U_(ij,kl) c_i^dagger c_j^dagger c_l c_k,
    rho_lj = <c_j^dagger c_l>,

extend U antisymmetrically in each pair. Exact Wick reorganization of
this quartic contributes

    Delta h_ik = sum_jl Uextended_(ij,kl) rho_lj.

The independent auditor derived this factor and sign. It also checked
the projection W^dagger U W with exterior-product W and the forward
normalization E_ab=U_projected_(ab,ab)/(2 pi).

`wick_frames.py` evaluates both rho=I/2 and the actual *leading free-sea*
two-cell covariance. The latter integrates the occupied physical Bloch
projector, including off-diagonal and intercell entries. The integral is
split at every Fermi root and repeated at tolerances 1e-10 and 1e-13.
For Team C the covariance matrices differ in norm by 5.79e-17; the fine
quadrature error estimate is 6.70e-14. These are small 2-by-2 Bloch
integrations (under one second locally), not microscopic many-body runs.

| Team C symbol at the same g=.13 | Roots | Pair-sum margin delta4 |
|---|---|---:|
| Leading g-squared symbol | -2.5964666, -.4889105, .4895539, 2.5958232 | .0012867513 |
| Exact-in-g empty-vacuum one-body component | -1.5668324, 1.5668270 | Not a four-root diagnostic |
| After half-density quartic contraction | -2.5949680, -.4907648, .4914091, 2.5943237 | .0012886736 |
| After leading-free-sea quartic contraction | -2.5912508, -.4867144, .4873244, 2.5906408 | .0012199863 |

The last row's smallest physical slope is 1.34530214e-18 per lambda
squared, close to its leading value. Its role is a reproducible
reference-sea matching calculation. It is **not a self-consistent
interacting self-energy**, and higher Fock terms, port-fourth-order
terms, readout distortion, auxiliary residuals and RG remain outside it.
The full-Fock pair norm divided by the slow velocity is about 448, so
a crude operator-norm bound alone cannot justify this matching point.

The auditor independently reproduced this retained-quartic result using
an analytic 2-by-2 occupied projector, composite Gauss-Legendre integration,
a derivative of the Gaussian quartic expectation for the contraction,
and real-determinant bisection for the roots. At 128 subdivisions its
covariance differs by at most 4.89e-15, its contraction by 2.96e-30,
and its four roots by 1.13e-12. See
`../auditor/wick_independent.py` and `../auditor/wick_team_c_audit.json`.

The nested `full_Fock_Wick` records additionally include every third- and
fourth-body coefficient of K2. `fock_wick.py` extracts these from the
high-precision residual and uses the complementary-minor determinant
formula for all Gaussian contractions. The complete-K2 Team C sea symbol
still has four roots with delta4=.0012199863081; the omitted-by-quartic-only
one-body correction has norm 3.68e-27. At the resolvable point this
correction is 4.75e-14 and the complete-K2 sea margin is .0134128535.
This extension passes an independent determinant expectation identity
E(rho+delta)=E_Wick(delta) to 2.23e-15 and reconstructs the higher Fock
matrix exactly to working precision. Its code-level independent review
is recorded separately. These complete-K2 records still omit lambda^4
terms and do not solve the interacting self-energy.

The bare projected quartic forward relative norms are .03666753 at the
resolvable point and .00549193 at Team C's point. The off-diagonal
opposite-pair quartets have magnitudes 1.71546e-10 and 2.80175e-20 per
lambda squared, with momentum mismatches -.1067182 and -.0012867513.
These projected quantities are smaller than the full operator norm
suggests, but they are not the complete forward or momentum budget.

## Periodic finite-size comparison

`effective_chain.py` retains the complete finite-g pair tensor on rings
of M=3,4,5 physical cells at identical coefficients. Every charge-sector
spectrum is computed. The independent Gaussian control uses the
physical tensor boundary convention: odd fermion number has periodic
momenta, even number antiperiodic momenta. Its complete spectra agree
with discrete Bloch occupation sums to at most 1.91e-21.

The effective ground charges are N=2,4,4 at M=3,4,5, with slow additional
charge levels nearby. These strong shell effects and the small sizes
preclude a central-charge fit. The M=3 centered 64-by-64 matrix is exported
for the literal finite-coupling comparison. This is K2 only; connected
three-cell K4 terms are not implicitly included.

### Final literal M=3 comparison

The polished IAS run `uc28-d-m3-polished-20261129t0003`, job 17797422,
completed with exit code 0:0 in 82 seconds. The solver worker independently
read `../data/m3/three_cell_comparison.json` and the literal record, checked
all three input hashes, and verified the parameter, phase, scalar and charge
conventions against the 80-digit pair coefficient and effective-chain input.
Both calculations use physical d=9, n=2, M=3, q=.5, w=.8, D=1, Delta=.5,
g=.1, t_d=.01, chi=2.5e-9 and the same matched phases. For each lambda the
field is h_L=lambda^2 chi, with no size-dependent retuning.

The physical clock code is orthonormal to 3.34e-16. It retains all 64
Fock states, with charge-block dimensions (1,6,15,20,15,6,1) and physical
charge Q=2N. The literal calculation retains 84,672 even-token states.
Its energy reference subtracts 3 e_v; restoring a common head coefficient
adds the same scalar 3 nu_head. The second-order scalar is exactly three
times the open-pair scalar, -0.03676753736088444 per lambda squared.
The comparison subtracts each operator's own vacuum scalar before taking
the full 64-by-64 operator norm, and keeps all nonquadratic entries.

| lambda | Vacuum-subtracted full-Fock error | Largest eigenpair residual | 100-times-residual diagnostic floor |
|---|---:|---:|---:|
| .1 | 1.90780329e-11 | 9.98340e-15 | 9.98340e-13 |
| .05 | 1.18960846e-12 | 9.31111e-15 | 9.31111e-13 |

Halving lambda reduces the centered error by 16.03724, giving a two-point
power 4.00335, consistent with omitted fourth port order. The smaller
error is only 1.28 times the stated diagnostic floor; the displayed power
is an observed finite-precision diagnostic, not a certified asymptotic
exponent. QR and Rayleigh-Ritz polishing reduced the largest raw
eigenspace Gram error from 5.35e-4 to 3.22e-13. The minimum code overlap
is .99987979, and the measured auxiliary gap remains above .73249.

Both exact and K2 ground states have N=2. The N=3 charge gap is
1.09477e-11 versus 1.08956e-11 at lambda=.1, and 2.72717e-12 versus
2.72390e-12 at lambda=.05. Their differences are below the diagnostic
floor and should not be interpreted as resolved sub-percent corrections.
The smallest adjacent literal spacings, 3.30343e-13 and 8.24894e-14, are
also **unresolved under the 100-times-residual criterion**. They cannot
support mode velocities or a central-charge extraction.

The separate audited bound in `../auditor/THREE_CELL_PARITY.md` proves
that the complete fixed three-cell sector has exactly 64 lowest states
in even parity and excludes its odd-parity states at these coefficients.
It does not compare different cell tilings or head numbers. This result
is a finite-coupling microscopic-to-full-Fock-K2 bridge in the specified
invariant sector, with global sector selection and a CFT theorem still open.

## Reproduction and scope

Use numpy, scipy and mpmath. The manager's `precision_suite.py` reproduces
the IAS coefficients, precision comparison and effective chains. The
two tiny postprocessors can run on fetched outputs:

    python solver/project_quartic.py --input team_c_80.json --output quartic_team_c.json
    python solver/wick_frames.py --input team_c_80.json --output wick_team_c.json

The solver folder paths must be used from the team directory or supplied
in full from the repository root. The source `leading_symbols.py` fixes
the reference coefficients and phases; no size-dependent retuning occurs.
The auditor's separate code establishes independent literal agreement,
checks the Wick/projection algebra, and reproduces the retained-quartic
reference-sea integral and roots. No human verification is implied.
