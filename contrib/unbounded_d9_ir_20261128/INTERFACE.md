# Team C interface for Team D and coordinator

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

The next discriminating calculation is the **complete connected three-cell
port-fourth-order operator at this same point**, projected with the actual
one-body and quartic terms retained. The one-edge non-scalar port K4 norm
is 1.31167e-7 before lambda^4. Relative to the smallest cell velocity this
alone is about .277 at lambda=.1 or .0692 at lambda=.05, so it cannot be
silently omitted. Its quartic-only part is smaller; the full three-cell
quadratic shift remains essential. Keep both M=2 oriented ports/winding
terms separate from bulk open-cluster coefficients. No sector-selection
claim is available for this point.
