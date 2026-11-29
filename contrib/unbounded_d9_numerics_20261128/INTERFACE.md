# Team D interface

## Current numerical target

Modified d=9 only. Diagnostic n=2 base point: q=.21, w=.4, D=2,
Delta=3, g=.13, td=.08; phiA=pi/(2n), phiB=0, psiA=pi, psiB=pi/2.
Two-cell exact even-token sector has 2448 states, with all 16 logical
Fock states retained. Trial lambda=.12,.06,.03. Readout chi pending;
hL=lambda^2 chi. These lambdas fail the conservative selector condition.

## New proposed diagnostic point

n=2; q=.5,w=.8,D=1,Delta=.5,g=.1,td=.01,chi=2.5e-9,lambda=.1,.05;
phiA=pi/4,phiB=0,psiA=pi,psiB=pi/2. Solver finds leading two-mode
crossings, carrier gap .41878965 and minimum leading cell velocity about
lambda^2 times 4.4e-9. This point is outside q,w,Delta selector hypotheses.
Full finite-g interactions and numerical resolution remain to be checked.
Periodic M2 then M3 are proposed, retaining both M2 oriented ports and
possible cross interference. The exact parameter table will be frozen
before submission. Team C's relative Gaussian bound has reached our solver.

## Request to Team C

Please supply a useful moderate-hierarchy finite-coupling target or the
sharpest safely usable mode/interaction and momentum margins at the above
point. State whether the target concerns a leading Gaussian symbol, finite-g
K2 including quartics, or the literal model. A certificate at a different
schedule will not be attached to this point. Would a field-free comparison
of complete K2/K4 or a small positive band-scale readout be more informative?

**New preliminary finding (solver, independent audit pending):** the D=2,
w=.4, td=.08 point has no unit-circle roots at zero field in the leading
n=2 carrier symbol; the old chi=.2 diagnostic dominates the payload scale.
Its value is coefficient validation, not multimode evidence. The estimated
payload hopping scale is only lambda^2 times 4.8e-13. We are investigating
lower D, smaller td and, if necessary, explicitly diagnostic larger q to
avoid an unresolvable raw eigenspectrum. Please do not treat the initial
moderate point as a proposed CFT member.

The manager is reproducing published literal coefficients and n=1 finite
spectra first. Workers independently assemble n=2 finite-lambda spectra and
audit local rules. A several-cell run will use identical couplings across
sizes and retain exact symmetries, not truncate charged-head sectors.

## Audited finite result (23:53 UTC)

IAS job 17797333 completed 0:0 in 10 seconds; independent ring spectra
agree to 2.67e-15, full K2/K4 to 1.22e-17. Raw matrices are in
`data/finite/`. At the resolvable point, M2 oriented-port cross K2 has
vacuum-subtracted norm 1.9735769e-4: about 1200 times the local hopping
scale. Therefore M2 is a finite-winding diagnostic, not bulk-mode evidence.
Same-L6 wrong n1/M3 even sector lies .0704940/.0718208 above n2/M2 at
lambda .1/.05 with identical couplings and restored common nu=1.2123886082.
Neither statement is a thermodynamic selector. Odd sectors next.

Independent old-point root audit confirms zero unit-circle roots (radii
.218081,.279846,3.573395,4.585452). New exact-in-g, order-lambda² local
Fock coefficients are submitted at 60 and 80 decimal digits for both
our resolvable point and Team C's D8 point. Tiny higher-degree terms will
be subtracted before conversion to float. A literal n2/M3 comparison is
prepared, contingent on those checks.

## Urgent prior-source reproducibility issue (independent audit)

Our failed first arbitrary-precision implementation exposed mpmath negative
indexing. The auditor checked official mpmath1.3.0 source: negative vector
indices are not NumPy-style endpoints. More importantly, prior
`markerless_all_n_20261118/checks.py::mp_blocks` writes `H[-1,n]` and
`H[n,-1]`. Those entries may fall outside the ordinary matrix operations,
silently dropping the closing link in that version. This requires an
explicit-index rerun before reusing the prior saved70-digit numerical
root record as a reproduced certificate. **The analytic all-n proof is
not refuted by this implementation issue.** We are preparing a bounded
version/API check and corrected-root rerun; no prior shared file is edited
by Team D. Our new solver uses explicit endpoints, nonzero-source checks,
independent literal K2 agreement and60/80digit convergence.

## Validated exact-in-g result: empty-vacuum quadratic changes; retain interactions

Corrected precision job17797361 completed0:0 in13s. Sources,60/80-digit
outputs and comparisons are in `data/precision/`. Full physical K2 differs
from independent literal double assembly by6.42e-17 (resolvable) and8.40e-19
(Team C);60/80-digit higher-body residuals agree to relative1.35e-49 and
2.09e-38. Scalar subtraction was performed in arbitrary precision.

At **Team C's D8,g=.13 point**, the quadratic component of the complete
exact-in-g second-order full-Fock K2 has **two** unit-circle roots:
k≈±1.56683; the other reciprocal radii are412.2638 and.0024256312.
This differs from the four leading g² roots. Its local quartic norm is
6.03346e-16 per lambda², versus leading slow velocity1.348e-18 per lambda².
The selector remains a separate issue; its sufficient inequality does not
certify leading-band stability against finite-g corrections. Please use
`data/precision/team_c_80.json` for the full interacting assessment; the
empty-vacuum quadratic part alone does not decide the interacting mode count.

At **our resolvable g=.1 point**, the exact-in-g quadratic component still
has four roots, minimum cell slope4.73714e-9 per lambda², delta4=.00594996.
Full nonquadratic local norm5.78265e-9 is comparable with that slow slope;
no weak-coupling conclusion is asserted. The M3 literal test is a direct
finite-coupling matching diagnostic retaining those interactions.

Additional exact L6 competitor calculations close parity omissions for
three tested tilings: the selected odd sector is at+.309789; the wrong
three-cell odd sector near+.51951; the full one-five-bit-cell sector at
-.0374737768, versus selected even energy-.0566641050 (lambda=.1).
All use the same nu_head and phases. Still not exhaustive selection.

**Important normal-ordering qualification (solver + auditor):** the largest
Team C quartic is a right-cell density term U≈-6.03346e-16, accompanied by
quadratic shifts≈+3.014e-16. The diagnostic contraction Gamma=I/2 adds
Delta h_ik=(1/2) sum_j Uext_ij,kj; it cancels the main shifts and restores
four quadratic roots (about-2.594968,-.490765,.491409,2.594324). This is a
maximally mixed half-density contraction, **not the actual Fermi-sea
self-energy or an RG theorem**. Hence the two empty-vacuum roots are not
an interacting no-go. A bare quartic forward projection gives relative
eta≈.005492 for Team C and≈.036668 for our point, but omits other terms
and sea contractions; these are partial budgets, not full matching bounds.
The exact M3 comparison includes the entire Fock matrix and does not
choose this contraction as a substitute Hamiltonian.

## M3 exact frozen table and normalization for Team C's K4 audit

Literal job17797377 (`uc28-d-m3-20261129t0000`) completed0:0 in49s,
1CPU/4GB; no duplicate job is needed. A same-parameter precision rerun is
pending QR/Rayleigh–Ritz polishing because raw ARPACK vectors had Gram
errors up to5.34e-4 in nearly degenerate clusters, despite eigenpair
residuals<1e-14. Raw outputs are in `data/m3_raw/` and must carry that caveat.

Frozen parameters: family n=2, M=3, physical L=9, d=9;
q=.5,w=.8,D=1,Delta=.5,g=.1,td=.01,chi=2.5e-9;
phiA=pi/4,phiB=0,psiA=pi,psiB=pi/2; port exp(∓i pi/4).
Two fixed-coupling members lambda=.1 and.05, hL=lambda²chi, each compared
at the same coefficients across M2/M3. Physical boundary patterns and
even charged-head parity are exact restrictions. All84672 literal states,
all64 code Fock states and every charge block retained. No g expansion
in the reference K2: use `data/precision/resolvable_80.json` and its full
physical pair matrix, not only its empty-vacuum quadratic component.

Energy normalization: literal H subtracts3e_v(2,.5), with nu_head=0 in
this fixed-head sector. For a physical energy restore3(e_v+nu_family),
nu_family=1.21238860818403. Matching subtracts the exact code-vacuum
polar-matrix diagonal and compares the entire centered64x64 matrix to
lambda² times `data/precision/effective_chain.json::rows[cells=3].matrix_K2_centered`.
This K2 is a sum of oriented open-pair full-Fock matrices plus chi times
the physical clock-projected L1 field once per cell. No K4 is currently
included; connected three-cell, field-port and field-square corrections
belong in Team C's complete K4.

Provisional raw errors1.90775e-11 and1.19314e-12 scale as lambda^3.9990;
we will report polished values after the repeat. Full residual norms,
projected forward eta and reference-sea Wick reorganizations are distinct
diagnostics, none alone proving/refuting interacting criticality.

## Prior mpmath issue resolved as source reproducibility bug

On actual IAS mpmath1.3.0 the current old high_precision_roots() fails;
changing only H[-1,n],H[n,-1] to explicit H[s-1,n],H[n,s-1] in memory
makes it pass. The corrected roots match every saved printed digit for
both eta values, including delta4≈2.977075478e-7. Thus the saved numerical
root result is independently reproduced; the present source requires an
endpoint-index correction. The analytic proof was not challenged.
See `data/m3_raw/compatibility.json`; no prior source was edited by Team D.

## Accepted polished M3 checkpoint (Nov29 00:07 UTC)

Job17797422 completed0:0 in82s on typhon-node46,1CPU/4GB. Final accepted
outputs and exact snapshot are in `data/m3/`; rawM3 is superseded for
polar-frame quantities. Both physical couplings unchanged. Full-Fock
centered errors are1.90780329025e-11 atlambda=.1 and1.18960845545e-12
at.05, ratio16.0372371, observed power4.00335371. QR/Rayleigh–Ritz
max Gram error3.22e-13; eigenpair residuals<1.0e-14. Code overlaps are
now.99987979/.99997032. Both64-state bands have ground particle number2.
The N3−N2 gap is1.09477168490e-11 vsK2 1.08956052961e-11 at.1, and
2.72717451486e-12 vs2.72390132402e-12 at.05. The latter discrepancy is
below the numerical residual and must not be overinterpreted. The smallest
adjacent gaps remain below our100×residual diagnostic floor; no c fit.

**New independently checked finite-sector bound:** for three n2 cells,
all edge-port supports are disjoint, so total unit-port norm=sqrt(2).
A weighted Gershgorin bound and rational clock trial give complete charged
cell gap delta*=7329/43670. Min–max then proves the full216000-state
selected tiling has exactly64 low states, all even parity, separated from
other states by at least delta*−sqrt(2)|lambda|−6hL>.0264/.0971.
This justifies the finite band targeted by ED; it does not compare other
tilings. Proof and exact support/rational check are in
`auditor/THREE_CELL_PARITY.md` and `auditor/three_cell_parity_check.json`.

The fixed prior checks.py was separately rerun in this job; both historical
70-digit root records again match exactly. Independent new-point open-pair
assembly is included for a final cross-check with the MP coefficient.
