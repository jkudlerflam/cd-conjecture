# First audited literal finite-coupling result

2026-11-28. **[Numerical; independently implemented agent audit.]**
IAS run `uc28-d-finite-audit-v2-20261128t2351`, Slurm **17797333**, completed
with allocation state `COMPLETED`, exit `0:0`, one CPU / 2 GB, on
`typhon-node26`; allocation elapsed time was 10 seconds. The suite used
8.25 seconds. The first run, job 17797319, failed while serializing a NumPy
boolean after one successful solve; its records are preserved separately.
The retry includes the explicit boolean cast and NumPy scalar serializer.

These are exact finite-coupling spectra of specified invariant sectors of
the **modified physical d=9 nearest-neighbour Hamiltonian**. No CFT,
central charge or general ground-sector statement is inferred. The
independent auditor reconstructed the nine-state bond and sector basis
without importing the author's `model.py` or `cluster.py`.

## Complete n=2 open-cluster coefficient check

At q=.21, w=.4, D=2, Delta=3, g=.13, td=.08, chi=.2, the full 2,448-state
even-token sector was diagonalized by exact conserved charge. All 16
low-band Fock states were retained and mapped into the orthonormal
physical clock code. The finite lambda field is hL=lambda² chi.

| lambda | Norm error after lambda² K2 + lambda⁴ K4 | Error / lambda⁶ | Largest eigenpair residual |
|---:|---:|---:|---:|
| .12 | 2.56780e-9 | 8.59950e-4 | 1.45e-14 |
| .06 | 4.02343e-11 | 8.62361e-4 | 1.23e-14 |
| .03 | 6.27741e-13 | 8.61098e-4 | 1.06e-14 |

The observed sixth-order behavior extends the prior n=1 finite-lambda
check to n=2 with its full Fock code. After removing the vacuum scalar,
the respective errors are 2.60566e-9, 4.08264e-11 and 6.37788e-13.
The independent K2/K4 operator differences are 1.04e-17 and 1.73e-18;
the largest independent low-spectrum difference is 9.85e-15. Physical-code
Gram error is 3.33e-16 and zero-port code residual is 2.12e-15. The smallest
auxiliary-band separation exceeds .8575 throughout.

This is a coefficient/readout diagnostic. The leading band at td=.08
has no Fermi crossings at zero readout, and chi=.2 overwhelms the intended
logical mode scale. Its successful perturbative matching does not make it
a multichannel infrared point.

## Periodic two-cell ring and a decisive finite-size artifact

At q=.5, w=.8, D=1, Delta=.5, g=.1, td=.01 and chi=2.5e-9, with fixed
family-n=2 phases `(pi/4,0,pi,pi/2)`, the literal six-site ring retains
**both oriented ports**. The complete K2 and K4 are obtained from their
sum before resolvent elimination.

The nonscalar norm of the cross-port K2 term is
**1.9735769116285514e-4 per lambda²**. This exceeds the leading open-bond
hopping norm, approximately 1.66e-7, by about 1,190. Thus replacing this
ring by two open effective bonds gives a substantial wrong operator. The
same-pair cross term is a finite-size winding effect; the two-cell ring is
not a useful bulk two-mode spectrum despite being an excellent literal
coefficient test.

| lambda | Full K4 error | Nonscalar K4 error | Nonscalar error / lambda⁶ | Largest eigenpair residual |
|---:|---:|---:|---:|---:|
| .1 | 3.105997e-9 | 6.366505e-11 | 6.36650e-5 | 5.89e-15 |
| .05 | 4.842102e-11 | 9.935482e-13 | 6.35871e-5 | 6.46e-15 |

The nonscalar error decreases by a factor 64.08 when lambda is halved,
consistent with a sixth-order remainder. Independent operator differences
are 1.14e-17 for K2 and 1.22e-17 for K4; exact low spectra agree within
2.67e-15. Physical-code Gram error is 2.22e-16. Minimum code overlap is
.999917 at lambda=.1 and .999980 at lambda=.05; the auxiliary separation
exceeds .7324.

The smallest adjacent low-level spacings are only 2.19e-13 and 5.42e-14,
respectively 37.2 and 8.4 times the largest eigenpair residual. These small
spacings are not precise mode measurements. Normal-ordering the whole
periodic Fock matrix also includes the Jordan-Wigner boundary parity
term; extracted higher degree is not automatically a bulk interaction.

## One wrong-length competitor at identical physical coefficients

Set the common head coefficient to
`nu=1+q²-4(e_v(2,q)+1+q²)=1.21238860818403` and compare the selected
(n=2,M=2) sector with the wrong-length (local n=1,M=3) sector on the same
physical L=6 ring. Crucially phi_A remains pi/4, all amplitudes and hL
are identical, and the exact extensive shift `M(e_v(local n,q)+nu)` is
restored in each sector.

| lambda | Selected-sector ground energy | Wrong-length even-sector ground energy | Wrong minus selected |
|---:|---:|---:|---:|
| .1 | -.0566641050293 | .0138299045724 | .0704940096017 |
| .05 | -.0564786706216 | .0153421375808 | .0718208082024 |

The wrong-length sector retains all 3,136 even-token states and all eight
low Fock states. Its independently implemented low spectra agree within
3.02e-15. The no-code charge blocks were also checked above the code band
in all three author calculations. Complementary odd-token sectors and
other cell partitions are not excluded by this table. The point violates
the published selector's q, w and Delta hypotheses; this comparison is
finite evidence against one competitor only.

## Next discriminating calculation

The fixed-parameter three-cell ring is the first size at which two
different edges cannot annihilate the charged-head pattern created by one
port. Its exact K2 is therefore the sum of the open-pair K2 operators,
with the physical field added once per cell. It avoids the two-cell
winding artifact at this order. The proposed literal calculation and
precision gates are in [M3_DESIGN.md](M3_DESIGN.md); its numerical outcome
must be recorded before making any further claim.
