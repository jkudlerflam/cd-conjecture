# Complete connected fourth order and the literal three-cell comparison

November 28, 2026 (America/New_York; follow-up calculations after 00:00 UTC
on November 29). **[Proved finite-order identities; numerical finite-cluster
comparison; independently audited by communicating AI agents.]**

The complete connected three-cell coefficient can be calculated from
two-cell resolvents. Including it explains Team D's resolved discrepancy
between the literal three-cell model and the full second-order Fock
Hamiltonian. The remaining discrepancy is below the declared numerical
floor, so no resolved sixth-order coefficient or all-scale claim follows.

## Exact coefficient and scope

Use the modified microscopic d=9 bond, fixed n and finite g, and the
Hermitian positive-overlap effective frame. The W product code and the
charged pair must have positive local excitation gaps. Let

    B_e=P V_e R V_e P,   A_e=P V_e R^2 V_e P,
    theta=Tr[(H_v-e_v)^+],   zeta=|v_0 v_n|^2.

Retain the scalars in A and B when multiplying them. For adjacent edges
e,f the entire connected fourth-order port coefficient is

    C_ef=theta {B_e,B_f}+{A_e,B_f}/2+{A_f,B_e}/2.       (1)

The clock endpoint-cofactor identity
(R_v)_(0,n)/(v_0 v_n)=-theta makes this formula stable even when the
endpoint amplitude is tiny. A full operator bound is

    ||C_ef|| <= 8 zeta^2 [theta/G^2+1/G^3]
              <=8 zeta^2 [n/(delta G^2)+1/G^3],         (2)

for charged-pair gap G and clock gap delta. This improves the earlier
leading O(zeta) connected estimate to O(n zeta^2), without dropping any
Fock sector or changing the physical Hamiltonian.

The complete ring M=3 K4 is the sum of three one-edge port/mixed terms,
three copies of (1), and field-square terms once per site. The actual L1
field is retained. If full two-cell K4 coefficients are embedded instead,
their duplicated field-square terms must be removed. No additional mixed
three-cell term survives the spectator cancellation.

Odd port orders vanish. On M=3, a first port produces two charged heads;
the next returning port must use the same edge. Thus three-edge winding
does not occur at order 4; order 6 is the first allowed order involving all
three edges. An independent n=1 calculation exhibits a nonconstant
sixth-order contribution involving all three edges. Its numerical value
is not transferred to n=2. M=2 has cross-port order 2 winding; M=4 admits
four-edge order 4 winding. Neither is included in the M=3 formula.

See [CONNECTED_FOURTH.md](channels/CONNECTED_FOURTH.md) for the derivation,
complete matrices and the independent literal checks. The scalar/degree
decomposition of an open local coefficient is meaningful; a global CAR
decomposition of the short periodic matrix also contains wrapping parity
strings and must not be interpreted as bulk interaction strengths.

## Fixed diagnostic and quantitative budget

The coefficients are identical to Team D's M=2/M=3 diagnostic:
n=2,q=.5,w=.8,D=1,Delta=.5,g=.1,t_d=.01,chi=2.5e-9, matched phases
pi/4,0,pi,pi/2, and h_L=lambda^2 chi. Each of lambda=.1 and .05 defines
one fixed Hamiltonian across sizes. This point remains outside the
prior ground-sector selector hypotheses.

The finite-g quadratic reference has physical slow cell slope
v_min=lambda^2*(4.73713794675e-9). It is a declared comparison scale,
not a measured interacting velocity or finite-ring many-body gap.

| Fourth-order object, before multiplying by lambda^4 | Vacuum-centered full-Fock norm |
|---|---:|
| One connected open triple | 2.77785192165e-8 |
| Three connected wedges on the ring | 7.33981909219e-8 |
| Complete ring K4 | 1.90188907554e-7 |
| Bulk local-support bound, 2 edges+3 triples+1 site | 3.45539258829e-7 |

The last row is independent of chain length for the stated bulk
decomposition, with separate treatment of small-ring winding. Its physical
ratio to v_min is .729426 at lambda=.1 and .182357 at lambda=.05. The smaller
finite-ring norm benefits from cancellations and cannot replace this local
budget in a thermodynamic argument. This is still an operator local norm,
not a CAR coefficient or projected-forward norm.

The exact two-cell reduction agrees with an independent full n=1
open/periodic 3136-state wave-operator calculation below 5e-18. Two
independent n=2 assemblies agree on the complete 64-state K4. No large
n=2 three-cell inverse or duplicate IAS job was needed.

## Accepted literal data and resolution limit

Team D's first M3 job 17797377 had small eigenpair residuals but a vector
Gram defect up to 5.34e-4. Those polar matrices are rejected for this
canonical comparison. We use its same-parameter QR/Rayleigh-Ritz rerun,
job 17797422, run `uc28-d-m3-polished-20261129t0003`, which completed 0:0.
All returned low-band vectors are orthonormalized before forming the
physical positive-overlap frame. Input files and hashes are preserved in
the matching folder.

Each complete matrix is centered by its own vacuum scalar. The reference
K2 is the full finite-g Fock matrix with arbitrary-precision scalar
subtraction, including its quartic and higher pieces. The observations are:

| lambda | Error against lambda^2 K2 | Error after complete lambda^4 K4 | Observed latter/v_min | Team D diagnostic floor |
|---:|---:|---:|---:|---:|
| .1 | 1.90780329025e-11 | 5.92518509e-14 | .00125079 | 9.9834e-13 |
| .05 | 1.18960845545e-12 | 1.02578173e-15 | .0000866162 | 9.3111e-13 |

The K2-only discrepancies are .402733 and .100450 of the slow reference
scale. Both post-K4 discrepancies are below the declared 100-times-maximum-
eigenpair-residual floor. That floor is a numerical diagnostic, not a
rigorous interval. Apparent division by lambda^6 gives similar numbers,
but **does not resolve a sixth-order coefficient**. The smallest adjacent
literal gaps are also close to this precision regime; no CFT fit is made.
Full matrices, sector data, Richardson estimates and the rejected-input
guard are in [threecell_budget.json](matching/threecell_budget.json).

For this finite even sector, [FINITE_M3_GAP.md](FINITE_M3_GAP.md) supplies
an exact rational isolation check: H0>=.6 Q and ||V||=sqrt(2), giving
band-separation lower bounds .31716 and .45858 at the two lambdas.
This supports the finite 64-state frame and coefficient calculation. It
does not provide a thermodynamic global spectral contour or a useful
slow-scale sixth-order remainder bound.

## Next calculation

Compute the complete n=2 sixth-order coefficient at these same physical
couplings, including the first allowed three-edge winding term and the
canonical normalization. The paired-port reduction suggests using
two-cell charged resolvents shifted by spectator-clock excitation
energies, rather than another full 84672-state inverse. Compare it with
polished literal data only after establishing an absolute numerical floor
below the predicted sixth-order correction. Merely reducing lambda makes
that resolution problem worse. A larger-cell CFT fit is not the next
supported step.

This checkpoint uses the same two researchers and independent auditor as
the first result, all explicitly selected as gpt-6-astra/max. Their
derivations, rejected shortcuts and independent reproductions are recorded
in the channels, matching and auditor folders. The microscopic all-scale
matching and unitary compact CFT remain open.
