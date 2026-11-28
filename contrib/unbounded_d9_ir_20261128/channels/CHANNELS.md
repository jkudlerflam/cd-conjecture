# Actual low-energy vertices of the modified d=9 chain

2026-11-28. **[Proved projection identities; numerical literal coefficient
extraction; independently agent-checked readout normalization.]**
The two-cell calculation uses the actual modified d=9 bond. All statements
about its Fermi points refer to the specified leading quadratic reference,
unless a finite-g reference is explicitly identified. No compact unitary
Virasoro central charge is established here.

## 1. Symmetry and normalization

In a selected n-data frozen cell the exact microscopic conserved charge
restricts to twice the logical fermion number. The readout is diagonal and
preserves that charge. There is no separate exact flavour-number symmetry
that would forbid pair transfer between branches. The matched phases break
the time-reversal assumptions that would force all opposite-pair sums to
coincide. In one translated frozen sector momenta are conserved modulo
2pi per cell, equivalently 2pi/(n+1) in physical-site units.

For the reference symbol h(k), let k_a be simple Fermi points and u_a their
**Euclidean-normalized physical orbital vectors**, not normalized vectors
of a whitening congruence. Then

    c_(x,i) = sum_a exp(i k_a x) u_(i,a) psi_a(x) + higher derivatives.

On a two-cell bond, form z_a=(u_a,exp(i k_a)u_a). Do not normalize z_a:
its squared norm is two because it evaluates the same continuum field on
two lattice cells. If the restricted-pair coefficient is

    H4 = sum_(i<j,k<l) U_(ij,kl) c_i^dag c_j^dag c_l c_k,

define

    W_(ij;ab)=z_(i,a)z_(j,b)-z_(i,b)z_(j,a),   a<b,
    Gamma_(ab;cd)=sum_(i<j,k<l) W_(ij;ab)^* U_(ij,kl) W_(kl;cd).   (1)

The continuum term is

    Gamma_(ab;cd) exp[i(k_c+k_d-k_a-k_b)x]
       psi_a^dag psi_b^dag psi_d psi_c.                          (2)

There is no extra 1/4 in (1), since both pair indices are restricted and
already antisymmetrized. For an onsite term replace z by u. A repeated
branch gives a zero wedge at this derivative-free order; retaining a
repeated branch requires point-splitting derivatives and a correspondingly
higher free scaling dimension.

The all-n distinct-pair-sum hypothesis implies that the only exactly
nonoscillatory derivative-free quartics at its reference Fermi points
are `Gamma_(ab;ab) rho_a rho_b`. Every different pair produces a nonzero
mismatch. Pairs sharing a branch include density-assisted bilinears;
their mismatch reduces to a difference of two Fermi points. Thus checking
only processes conventionally named Cooper transfer is not sufficient.
None of these observations licenses deleting an oscillatory term at the
matching scale or replacing bare mismatches by dressed ones.

Use `psi_a proportional to exp(i phi_a)` and chiral commutator matrix
`J_aa=sign(v_a)`. The physical density is
`rho_a=J_aa partial_x phi_a/(2pi)`. With

    H_G=(1/4pi) integral dx (partial_x phi)^T (V0+E)(partial_x phi),

the forward quartic contributes, for a!=b,

    E_ab = J_aa J_bb Gamma_(ab;ab)/(2pi).             (3)

Diagonal E entries include the actual quadratic and self-energy velocity
corrections. Equation (3) by itself is not the complete dressed E. If a
density convention without J is used, the offdiagonal matrix is conjugated
by J and has the same relative norm because J commutes with diagonal V0.

## 2. The physical L1 readout necessarily generates interactions

For the actual clock, with `C_ij=<v,D_i (H_v-e_v)^+ D_j v>`, the code term is

    -h_L^2 [sum_i C_ii n_i+2 sum_(i<j) C_ij n_i n_j].   (4)

Every C_ij>0 for q>0 by the exact current formula. Therefore its projected
quartic is

    Gamma^L1_(ab;cd) = -2h_L^2 sum_(i<j) C_ij
                           W_(ij;ab)^* W_(ij;cd).      (5)

Its forward diagonal is nonpositive and is strictly negative whenever
at least one corresponding orbital wedge is nonzero. Offdiagonal pair
vertices need not vanish. Their complex phases depend on the branch gauge;
their magnitudes and the forward diagonal are gauge invariant.

The same field also changes both endpoint wavefunctions and charged
denominators. Those effects are retained in the complete mixed coefficient
of [READOUT_BOUND.md](READOUT_BOUND.md), including its improved bound.
Neither (4) nor (5) should be used as a substitute for that coefficient.
In particular the readout cannot be treated as only a chemical potential.

## 3. Shared n=2 diagnostic and an actually generated pair transfer

Use the matched physical phases and

    n=2, q=.21, w=.4, Delta=3, D=8,
    eta=.001, t_d=eta/D^2=.000015625, epsilon=1e-8,
    zeta=.0016258508175330565,
    s0=zeta/D^6=6.2021286679575215e-9,
    W=lambda^2 g^2 s0,       h_L=W epsilon/q^2.

This is a numerical four-root diagnostic, not an interval-certified
instance of the nested arbitrary-n schedule. The physical reference roots
and signed eigenvalue slopes in units W are:

| a | k_a | signed slope / W |
|---:|---:|---:|
| 0 | -2.596466572896352 | -1.4658187611347555e-8 |
| 1 | -0.4889105386176473 | -1.2860742497620546e-8 |
| 2 | 0.48955391425030004 | 1.2860672176047993e-8 |
| 3 | 2.595823197263699 | 1.4658278964201924e-8 |

The full literal two-cell coefficient K24, multiplying `lambda^2 g^4`,
has quartic operator norm `2.112186807219673e-12`. Its scalar, complete
quadratic part and quartic Fock lift reconstruct all sixteen logical
states with residual `1.9063251745526705e-24`. The same literal K22 matches
the independently computed carrier hopping to relative `7.95e-16` and
the summed onsite matrix to relative `9.32e-11`; the latter subtraction
removes scalar energies. These checks ground the projection in physical
code states instead of importing a free symbol alone.

The closest different branch-pair sums are (0,3) and (1,2):

    k_1+k_2-k_0-k_3 = 0.0012867512653058633.

The actual conversion quartic gives

    Gamma24_(03;12)/(lambda^2 g^4)
       = 9.80534792913266e-17 + 1.187749810374636e-19 i,
    Gamma24_(03;12)/(W g^2)
       = 1.5809649322160463e-8 + 1.915067993527752e-11 i,
    |Gamma24_(03;12)|/(W vhat_min) = 1.2293028470536218 g^2.  (6)

It transfers one left and one right mover into a different left/right
pair. It is symmetry allowed and nonzero, and becomes oscillatory only
beyond the scale set by its mismatch. This directly refutes an assumption
that all conversion quartics are forward density terms.

At this same point the actual readout contributes, in the saved branch
gauge,

    GammaL1_(03;12)/h_L^2
       = 2.6038214905989097e-7 + 1.520282576506479e-16 i.   (7)

The auditor independently rebuilt the 3x3 clock response and applied the
four chiral-mode operator to a sixteen-dimensional Fock basis. It obtained
the same coefficient to relative roundoff and confirmed the sign and
restricted-pair normalization. That independent reproduction verifies
the readout projection; it is not an independent arbitrary-precision
certificate of the much smaller conversion coefficient.

The direct forward coefficients, with all six branch pairs retained, are:

| branch pair | Gamma24/(W g^2) | GammaL1/h_L^2 |
|---|---:|---:|
| (0,1) | -8.3649456952e-9 | -2.6149781719e-7 |
| (0,2) | 7.4428310632e-9 | -1.1157615240e-9 |
| (0,3) | -1.3934811156e-8 | -2.9677545604e-7 |
| (1,2) | -1.0624727096e-8 | -2.2845172055e-7 |
| (1,3) | 7.4425681069e-9 | -1.1157745787e-9 |
| (2,3) | -8.3689769411e-9 | -2.6149801704e-7 |

Thus the conversion contribution has both signs. Using (3), the direct
forward-only relative Gaussian norms are

    eta_conversion = 0.3249205308741792 g^2,
    eta_readout = 6.0752718933852785 h_L^2/W.          (8)

The total eta additionally contains finite-g quadratic corrections,
filled-sea self-energy, fourth-port/mixed/field terms and higher running
vertices. The large full-operator ratio cannot replace this projection,
and these smaller projected ratios cannot replace the omitted corrections.
The matching researcher's separate self-energy calculation is needed to
test whether the small pair-sum mismatch survives.

## 4. What this does and does not provide for an RG budget

For a fixed finite n, let the fully matched dressed Fermi momenta retain
a positive nonforward mismatch delta_dressed. A conditional perturbative
estimate with `|d y/d ell|<=A_n y^2` gives

    y(ell)<=y(0)/[1-A_n y(0) ell],
    ell_delta=log(Lambda/delta_dressed),
    A_n y(0) ell_delta < 1                           (9)

as a sufficient no-blowup budget before the oscillatory cutoff. Equation
(9) is the elementary comparison solution of that assumed flow bound.
It is not a derivation of the flow bound or a microscopic RG theorem.
Unequal velocities, derivative corrections, generated couplings, running
self-energy and the residual auxiliary coupling must be included to turn
it into one. At the numerical bare mismatch the logarithm with Lambda=1
is `6.6556346361`, but dressed momenta may change that number.

The exact finite-order Gaussian covariance estimate in
[the manager's budget](../GAUSSIAN_BUDGET.md) bounds all higher neutral
integer vertices once the full relative forward matrix is controlled.
The quartet in (6) shows why an additional nonforward/dressed-momentum
condition remains necessary. All coefficients may be chosen once at fixed
n; none should be changed as cell number grows to hide an infrared error.

The old q=.21,w=.4,D=2,t_d=.08 tensor is a useful local coefficient test,
but the matching worker found no four-root reference in the tested field
range. It must not be attached to the four-root claim above. The stronger
finite-h endpoint lemma applies independently of that failed diagnostic.

## 5. Reproduction and limitations

[check_channels.py](check_channels.py) reads the shared physical vectors,
rebuilds the literal two-cell coefficients and saves every even conversion
coefficient through degree sixteen, with its full Fock matrix. It also
saves the complete six-by-six projected pair tensor and all fifteen
different-pair mismatches. The measured runtime was about 0.08 seconds
including the finite-g source/mixed-bound check, with one worker; no
cluster or many-cell run was needed for this check.

The output is double precision, with residuals and input hashes in
[checks.json](checks.json). The coefficient may be nonzero far below the
full matrix norm, so norm-scaled reconstruction residuals and independent
normalization checks are reported. No interval enclosure, self-consistent
infrared solution, central-charge fit or new unbounded-c theorem is claimed.
