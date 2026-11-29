# Parameter and precision window

2026-11-28. Solver worker `/root/solver`, requested model `gpt-6-astra`,
reasoning `max`. These are diagnostics, not a microscopic CFT claim.

## Two different purposes

The existing coefficient test uses n=2, q=.21, w=.4, D=2, Delta=3,
g=.13 and t_d=.08. Direct carrier algebra gives
eig(-Herm(T)) approximately (-5.34218415e-11, 1.75499859e-8).
At zero readout its reciprocal polynomial has root radii
(4.58545, .218080, .279845, 3.57339), hence **no Fermi crossings**.
The chi=.2 readout remains useful for testing field-square and mixed
fourth-order terms; it is not a two-mode infrared point.

Team C's separate common point retains the sector-theorem hypotheses:
q=.21, w=.4, D=8, Delta=3, t_d=1.5625e-5, epsilon=1e-8. Its exact
nonzero-port selector is available at lambda=1e-7. However its smallest
physical cell velocity is about 1.35e-32 at g=.13. A double-precision
diagonalization of the microscopic Hamiltonian cannot resolve that scale.
Use scalar-subtracted resolvent coefficients there. See Team C's
`matching/common_point.json`; no hypothesis is transferred between points.

## Resolvable finite-coupling diagnostic proposed for the new run

| Coefficient | Value |
|---|---:|
| Physical dimension / data bits per cell | 9 / 2 |
| q | .5 |
| w | .8 |
| D | 1 |
| Delta | .5 |
| g | .1 |
| t_d | .01 |
| chi in h_L=lambda^2 chi | 2.5e-9 |
| phi_A, phi_B | pi/4, 0 |
| psi_A, psi_B | pi, pi/2 |
| Frozen ring-run lambda values | .1, .05 |

The phases and all amplitudes are unchanged as cell count grows. The
carrier gap is approximately .41878965. The leading maximum hopping
singular value is approximately 1.66001e-7 per lambda squared; the
smallest Euclidean-normalized cell slope is approximately 4.4e-9 per
lambda squared. Thus the slow-mode scale at lambda=.1 is about 4.4e-11,
which is measurable only with reported absolute residuals and enough
separation from roundoff. This point has q>1/4, w>1/2 and Delta!=3:
**the published ground-sector theorem does not apply**. It is an exactly
invariant fixed-cell-sector diagnostic and requires independent
ground-sector work before any microscopic ground-state conclusion.

Four roots of the leading quadratic symbol do not establish weak
interactions. The follow-up retains the entire finite-g two-cell Fock
matrix, extracts but does not discard quartic and higher terms, and
compares its many-cell predictions with exact-sector spectra.

## Boundary and finite-size controls

The open two-cell quadratic onsite blocks can be much larger separately
than their bulk sum. A short open chain is therefore unsuitable for
reading bulk velocities without treating these endpoint fields.
Periodic physical-cell sectors remove this edge artifact. All embeddings
use the ordinary tensor basis of physical code states; no extra
Jordan-Wigner boundary string is added by hand.

There is a further two-cell-ring exception. Its two oriented ports
couple the same two charged cells, so their second-order cross terms may
survive. A periodic two-cell K2 must be obtained directly from its summed
port operator, not by adding two open-bond effective matrices. For three
or more cells the two distinct edges cannot annihilate the charged-head
pattern made by one port at second order. The complete K2 is consequently
the sum of the open-pair matrices plus the readout once per cell. This
does not extend to K4: connected three-cell contributions must be kept.

## Simplicity remains limited

At the resolvable point the conventional head chemical potential
nu_head=1+q^2-(n+2)E_n is 1.21238860818403. After the documented diagonal
rewriting of the boundary bias, the onsite coefficients are nu_head-1
on W, nu_head+Delta on A/B, nu_head+Delta+D on XA/XB, and h_L on L1.
The unit express/switch amplitude fixes the common scale. The largest
of these nonzero coefficients divided by h_L is about 1.085e11 at
lambda=.1 and 4.340e11 at lambda=.05. This diagnostic improves visibility
but is not a near-uniform-coefficient construction. These are microscopic
coefficient ratios, separate from the small emergent mode velocities.
