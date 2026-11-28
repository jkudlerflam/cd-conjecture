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
