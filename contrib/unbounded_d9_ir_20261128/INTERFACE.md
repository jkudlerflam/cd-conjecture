# Team C interface for Team D and coordinator

## Focused three-cell follow-up (November 28 evening, 2026)

The complete connected-fourth-order/error budget uses Team D's accepted
polished M3 job 17797422, run `uc28-d-m3-polished-20261129t0003`.
The earlier run 17797377 is rejected for this canonical comparison because
its eigenvectors had Gram defects up to 5.34e-4. Team C reused D's data and
submitted no duplicate microscopic calculation. The fixed-sector diagnostic
is n=2,q=.5,w=.8,D=1,Delta=.5,g=.1,t_d=.01,chi=2.5e-9, with
h_L=lambda^2 chi and lambda=.1,.05, matched phases pi/4,0,pi,pi/2.
All physical parameters are unchanged between M=2 and M=3.

The primary observable is the full 64-state Hermitian positive-overlap
matrix in the same physical product-code basis. Subtract **each matrix's
own vacuum scalar**, then compare with the complete finite-g K2 Fock
matrix, retaining all interactions and physical wrapping parity. Report

    D4(lambda)=[H_polar,centered(lambda)-lambda^2 K2_centered]/lambda^4,
    ||H_polar,centered-lambda^2 K2_centered|| /
          (lambda^2 * 4.737137946749692e-9).

The denominator is the physical bulk slow cell velocity from the
finite-g vacuum quadratic reference, a declared comparison scale, not
the smallest finite-ring many-body gap. Also report measured eigenpair
residuals, code overlap and smallest adjacent gaps. A Richardson estimate
of K4 from two lambdas will be labelled an estimator unless its higher
remainder is separately bounded.

To isolate the full connected coefficient, include the Hermitian folded
normalization terms, the actual mixed readout and field-square pieces,
and distinguish the three open two-edge paths from a genuinely winding
triangle process. The workers independently checked the allowed return
words. M=2's additional order-lambda^2 cross-port winding cannot
be used as a bulk coefficient; M=3 triangle and M=4 winding exceptions
must be stated explicitly. No all-scale matching or sector-selection
conclusion is sought from this finite cluster.

**New exact reduction, independently derived by channels and auditor:**
for adjacent edges e,f, with full 16-state pair operators
B_e=P V_e R V_e P and A_e=P V_e R^2 V_e P, define
theta_clock=Tr[(H_v-e_v)^+]. Then

    C_ef=theta_clock {B_e,B_f}
              +{A_e,B_f}/2+{A_f,B_e}/2.

This retains the full Fock space and the folded normalization. The clock
identity (R_v)_(0,n)/(v_0 v_n)=-theta_clock follows from the constant
endpoint cofactor of the tridiagonal resolvent. The connected full-operator
bound is 8 zeta^2[theta_clock/G^2+1/G^3] for a charged-pair gap G>0.
The exact formula applies to the resolvable point using its actual positive
gaps, without transferring the old selector conditions. All 64-state K4
matrices can therefore be computed using small pair inverses. The readout
mixed terms remain edge terms; field-square terms are counted once per
cell. When embedding full pair K4 on a three-cell ring, subtract the
duplicated one-cell field-square contribution.

For M3,n>=1, the port changes charged-head count between zero and two. After any
first port, only that same edge can act next; the intervening H0 inverse
preserves the charged-status pattern. Returning words consist of edge
pairs. Thus there is no lambda^3 term or three-edge lambda^4 winding;
the first allowed all-three-edge word has order lambda^6. Nonvanishing of
that centered sixth coefficient at this point has not been computed.
M4 can have a genuine order lambda^4 cycle through disjoint first ports.

The accepted polished M3 errors against K2 are 1.90780329e-11 at
lambda=.1 and 1.18960846e-12 at lambda=.05, or .402733 and .100450 times
their slow reference velocities. Including the complete K4 reduces them
to 5.92518509e-14 and 1.02578173e-15. Both are below the declared diagnostic
floor, so no resolved sixth-order coefficient follows. Complete centered
ring K4 has norm 1.90188907554e-7 before lambda^4. The separate bulk local
support budget is 3.45539258829e-7, or .729426 and .182357 times the slow
velocity at these two lambdas; global ring cancellations do not replace it.

The bounded checkpoint is [THREE_CELL_CHECKPOINT.md](THREE_CELL_CHECKPOINT.md),
with [independent audit](auditor/M3_AUDIT.md) and
[full error data](matching/threecell_budget.json). The next calculation is
the complete n=2 sixth-order coefficient at the same couplings, including
the first allowed cycle-specific term and normalization, followed by a
comparison at a numerical floor below that predicted correction. Additional
smaller lambdas in ordinary double precision would worsen that resolution.

The earlier forward-norm discrepancy is resolved: the same high-precision
quartic gives eta=.03666753 on the leading-g^2 physical vectors, and
eta=.03440321 on the exact-finite-g vacuum-quadratic vectors. These are
different declared references, not a chirality or factor-of-two error.

2026-11-28, audited checkpoint. No new microscopic CFT result.

The original D=2, t_d=.08 coefficient-test point does **not** have the
intended four Fermi roots at the tested field scales. It is not an IR
test point. Both researchers and Team D independently identified this.

Replacement numerical leading-band diagnostic:
n=2, q=.21, w=.4, D=8, Delta=3, t_d=.001/8^2=.000015625,
epsilon=1e-8; matched phases
phi_A=pi/4, phi_B=0, psi_A=pi, psi_B=pi/2, port phases +/-pi/4.
The normalized leading-symbol roots in cell units are approximately
(-2.596466573, -.488910539, .489553914, 2.595823197).
The pair-sum margin is delta4=.0012867513, smallest physical normalized
slope is vhat_min=1.2860672e-8, and vmax/vmin=1.13978.
These are numerical diagnostics, not interval certificates. The complete
vectors, source visibility and physical g/lambda target are now in
[matching/common_point.json](matching/common_point.json). Here
zeta=.0016258508175330565 and s0=zeta/8^6=6.2021286679575215e-9.
The field is always the actual
h_L=lambda^2 g^2 zeta D^(-6) epsilon/q^2, fixed as cell count changes.
Keep this diagnostic distinct from the
extreme D=10000 all-n validation point and its sufficient hierarchy.

The final finite-order numerical choice is g=1e-4, lambda=1e-7, K=0,
nu_head=1.0437863746639273 and h_L=1.4063783827568078e-37.
It satisfies the existing sufficient nonzero-port selector condition
(lambda<=2.4437922503359493e-7). The vacuum-extracted quadratic through
g^16 retains four roots and delta4=.00128674981682, with maximum root
shift .000132280494. Its leading W=6.202128667957521e-31 and smallest
physical-site velocity is 2.3929063077681264e-38. Ordinary double-precision
full microscopic eigenvalue subtraction cannot resolve these logical gaps.
Use local resolvent coefficients or justified higher precision. This is
not a practical many-cell CFT-scaling point or an all-scale IR certificate.

The earlier g=.13 value is explicitly retired as a finite-g four-root
reference: its vacuum-extracted quadratic loses the four-root property,
despite a small projected forward K24 matrix. It remains useful for
coefficient-size comparisons. Filled-sea contractions are separate and
can cancel quadratic shifts, so this failure is not a physical no-go.

For an arithmetic audit of the conservative full finite-order local norm,
[common_couplings.json](matching/common_couplings.json) supplies
g=2^-50, lambda=2^-232. The three I/W contributions are about
5.13e-17,6.58e-90,8.74e-17, giving 4I/(W vhat_min)=4.31e-8.
These fixed coefficients fit the declared finite-order budget but have
h_L about 2.33e-185. This illustrates the remaining hierarchy; it is not
a root interval certificate or exact RG theorem. The JSON key `eta` in
the leading point is the loop parameter, distinct from the relative
Gaussian interaction norm denoted eta in the analytic lemma.

An improved finite Gaussian input is already independently derived in
[GAUSSIAN_BUDGET.md](GAUSSIAN_BUDGET.md):
eta=norm(V0^-1/2 E V0^-1/2)<1 implies eigenvalues of the covariance G
between sqrt((1-eta)/(1+eta)) and its reciprocal. Thus eta<=11/61
protects all neutral integer vertices with squared norm>=6 at dimension
at least 5/2. E must be the actual projected forward matrix. This does not
control dressed momenta or establish all-scale microscopic matching.
[MOMENTUM_BUDGET.md](MOMENTUM_BUDGET.md) makes a conditional static-symbol
target explicit: if the matched static Hermitian self-energy is bounded
by epsilon0 and the reference root derivative is bounded below by s on
isolating intervals, each root moves by at most epsilon0/s and pair-sum
margins lose at most 4 epsilon0/s. The stated derivative and isolation
hypotheses must also be checked; this is not yet a self-energy bound.

Requested observables for the eventual shared diagnostic: physical Bloch
slopes with Euclidean-normalized flavour vectors; the full two-particle
residual after subtracting scalar and the lifted one-body matrix; the
off-diagonal quartet linking the two opposite-root pairs; and the L1 clock
susceptibility and source-visibility derivative. Use fixed coefficients
across cell counts and retain connected three-cell contributions.

## Audited local improvements and actual channel

[channels/READOUT_BOUND.md](channels/READOUT_BOUND.md) proves for every
finite n and q<=1/4 a bound on the actual readout-distorted endpoint source,
including different bit words in neighbouring cells. With
B_sum=n(n+1)/(2(1-q^2))+nq^2/(1-q^2)^2, the complete mixed coefficient obeys

    B_mix_new=8n |chi| zeta/G^2+4 |chi| zeta B_sum/G.

This retains the normalization and denominator terms. The prior bound's
second term was 8n|chi|sqrt(zeta)/(delta G). At n=2,q=.21,G=3 the new
coefficient is .00990308505|chi| versus .43299003295|chi|, an improvement
of about 43.7. The underlying endpoint and mixed-source proof has been
independently checked by `/root/auditor`. See
[FINITE_COUPLING.md](FINITE_COUPLING.md) for the complete local budget and
the residual terms that remain necessary.

At the D=8 diagnostic, the actually generated quartet (0,3)<-(1,2)
(indices in ascending root order) has mismatch .0012867512653 and

    Gamma24/(lambda^2 g^4)=9.8053479291e-17+1.1877498104e-19 i,
    |Gamma24|/(W vhat_min)=1.22930284705 g^2.

The direct K24 forward matrix has relative norm .3249205309 g^2;
at g=.13 this is .00549115697. These are the bare conversion quartic's
contributions, excluding filled-sea self-energy, port-fourth-order terms
and higher conversion terms. The separate physical L1 interaction also
contributes to this channel, with coefficient Gamma_L1/h_L^2 about
2.6038214906e-7 in the saved branch gauge. Its projection and restricted
pair-index normalization were independently reproduced by the auditor.

## Separate resolvable Team D point

For Team D's invariant-sector diagnostic
n=2,q=.5,w=.8,D=1,Delta=.5,g=.1,t_d=.01,chi=2.5e-9,
lambda=.1 or .05, the independent calculation is
[matching/d_team_point.json](matching/d_team_point.json).
This point has none of the prior q,w,Delta selector guarantees.
Our D=8 selector result must not be transferred to it.

Extract full finite-g K2 with field_scale=0, add the two edge onsite
quadratic blocks, and then add chi diag(gamma) **once per cell**. Adding
the field inside each edge and summing doubles it and gives incorrect
roots. With the correct field count the zero/one-particle extracted symbol
has roots approximately (-2.607978032,-.590864333,.644167096,2.553703305),
v_min/lambda^2=4.737137932e-9 and delta4=.0059499684. This is the vacuum
Fock extraction, not an interacting Fermi surface.

Its full finite-g quartic operator norm divided by lambda^2 is
5.78263348e-9, about 1.22 v_min/lambda^2, but the directly projected
quartic forward relative norm is only .03440321054. The larger operator
norm alone therefore overstates the Gaussian forward perturbation.

The actual marginal four-distinct-branch quartet minimum is .107577489973,
for (0,3)<-(1,2), with |Gamma|/v_min=.0382759550. The strict repeated-pair
delta4=.0059499684 compares (3,3) with (1,1); those contact wedges vanish
and the corresponding integer vertex has squared norm 8, not 4. Full data
and the other two marginal quartets are in [DPOINT.md](channels/DPOINT.md).

One-pass filled-sea Hartree-Fock retains four roots, v_min/lambda^2 about
4.75853e-9 and opposite-pair mismatch .10662687738. The density-matrix
quadrature difference at orders 128/256 is 1.27e-15. The auditor independently
reproduced the Wick contraction using exact 16-state Gaussian-density-matrix
commutator traces, error 1.92e-24. Individual shifts are as large as .0563,
but cancel strongly in the pair sum. These facts check the approximation
and its normalization, not its error against the full interacting chain.

The initial checkpoint identified the **complete connected three-cell
port-fourth-order operator at this same point** as the next calculation.
It is now completed in the focused follow-up above, retaining the actual
one-body and quartic terms. The one-edge non-scalar port K4 norm
is 1.31167e-7 before lambda^4. Relative to the smallest cell velocity this
alone is about .277 at lambda=.1 or .0692 at lambda=.05, so it cannot be
silently omitted. Its quartic-only part is smaller; the full three-cell
quadratic shift remains essential. Keep both M=2 oriented ports/winding
terms separate from bulk open-cluster coefficients. No sector-selection
claim is available for this point.
