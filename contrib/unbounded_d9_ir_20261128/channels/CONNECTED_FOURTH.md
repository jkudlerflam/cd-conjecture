# Complete fourth order on an open triple and the three-cell ring

2026-11-28 America/New_York (2026-11-29 UTC). **[Proved finite-order factorization; independently agent-derived
and checked; numerical complete matrices.]** This concerns the modified
nine-state model at fixed n, with finite g included in the cell Hamiltonian.
It supplies the missing complete connected three-cell coefficient at Team
D's diagnostic. It does not establish an all-scale matching or CFT theorem.

The actual new calculation needs only the existing two-cell inverse and
matrices of size at most 64. No n=2 three-cell 84,672-state inverse is formed.

## 1. Canonical expansion and exact odd-order exclusion

Subtract the zero-port single-cell vacuum energy and write

    H(lambda)=H0(g)+lambda V+lambda^2 F,
    H0=sum_x h_x(g),  P=product_x P_x,
    R=Q H0^(-1) Q,   F=chi sum_x N_(L1),x.

Assume the local W code remains the ground eigenspace and the charged pair
inverse exists with positive gap G. This holds under the prior sufficient
modified-family hypotheses. At Team D's separate diagnostic it is verified
by the stated finite-gap check, without transferring the selector theorem.
All formulas refer to the Hermitian positive-overlap/direct-rotation frame.
With `B=P V R V P`, `A=P V R^2 V P` and `F0=P F P`,

    K2=F0-B,
    K4port=-P V R V R V R V P+{A,B}/2,
    K4mixed=P V R F R V P+P F R V R V P+P V R V R F P
                 -{A,F0}/2,
    K4field=-P F R F P.                              (1)

The physical coefficient is `lambda^4 K4`. Neither the normalization
anticommutators nor the excited uncharged W-clock states in R may be
dropped.

Let N_C count charged heads, independent of which charged species they
have. H0 and F preserve N_C; every port is WW <-> charged-charged and
changes N_C by +2 or -2. Therefore `U=i^(N_C)` satisfies

    U H(lambda) U^dag=H(-lambda),   U P=P.             (2)

The canonical effective operator is even in lambda, on every graph. This
can also be seen term by term: any returning word has as many pair-creation
as pair-annihilation ports. In particular **a triangle lambda^3 process
vanishes exactly**. Vertex-incidence parity alone would permit one use of
each triangle edge; the actual head kinematics forbids that word.

For three cells, after a first port the charged pattern is CCW. Any
different edge has mixed CW endpoints and cannot act; the next port must
be on the same edge. Resolvents preserve this charged-status pattern.
At four-port order the only surviving words are one edge four times, or
two edges in consecutive equal-edge pairs. This observation gives the
complete factorization below.

## 2. Exact pair data and fixed endpoint return

On an oriented edge e=(x,x+1), define the full code matrices

    B_e=P_e V_e R_e V_e P_e,
    A_e=P_e V_e R_e^2 V_e P_e,                        (3)

where `P_e=P_x P_(x+1)` and the pair inverse includes finite g exactly.
Both matrices are positive. Keep their vacuum scalars in (3); centering
them before multiplication would lose genuine fourth-order one-body and
interaction terms.

Let v be the normalized positive W-clock vector on positions 0,...,n and

    alpha=v_n v_0>0,  zeta=alpha^2,
    R_v=(H_v-e_v)^+.

A port requires the left W head at n and the right one at 0. A returning
port leaves these clock positions fixed. Thus the neutral output after
two ports is exactly

    V_e R_e V_e P_e = |n,0>_clock tensor (B_e/alpha).  (4)

The code is identified with the physical ordered bit-word basis. Formula
(4) includes every logical Fock state; it is not a one-particle reduction.

For two adjacent edges a=(0,1), b=(1,2), include the spectator ground
clock in (4). In the overlap through the three-cell neutral inverse, the
two outer clocks must remain in their ground state. Only the shared clock
can be excited. Hence

    (V_a R V_a P)^dag R (V_b R V_b P)
        = r B_a B_b,
    r=(R_v)_(0n)/(v_0 v_n).                          (5)

The tensor embeddings of B and A in (5) are ordinary physical code tensor
embeddings. No extra normalization of a flattened multi-cell state is used.

## 3. Endpoint cofactor identity and the connected coefficient

The tridiagonal clock has offdiagonal entries -q. Its endpoint cofactor
is q^n, independent of the spectral variable. For eigenvalues
`e_0=e_v<e_1<...<e_n`, expand

    [(H_v-z)^(-1)]_(0n)=q^n/product_j(e_j-z)

at z=e_0. Matching its pole residue and regular part yields

    r=-sum_(j=1)^n 1/(e_j-e_0)=-Tr R_v < 0.         (6)

This identity was independently derived by the auditor. It avoids dividing
a numerically tiny offdiagonal matrix entry by a tiny endpoint amplitude.

Combining (1), (5) and the normalization terms gives the exact full
connected open-three-cell port coefficient

    C_012 = Tr(R_v){B_01,B_12}
                 +{A_01,B_12}/2+{A_12,B_01}/2.      (7)

It is a 2^(3n)-dimensional operator obtained from two 2^(2n)-dimensional
pair matrices. It retains all finite-g density, exchange, correlated
hopping and higher-body pieces.

Using `beta=||V_e P_e||=sqrt(2 zeta)` and pair gap G,

    ||B||<=2zeta/G,       ||A||<=2zeta/G^2,
    ||C_012||<=8zeta^2[Tr(R_v)/G^2+1/G^3]
             <=8zeta^2[n/(delta G^2)+1/G^3],          (8)

if the W-clock gap is at least delta. This improves the previous connected
bound's leading O(zeta) factor to O(n zeta^2). It is a full operator-norm
bound independent of the number of cells, not a global extensive-error
comparison. Scalar-subtracted operators can be bounded by twice (8), but
the scalar must first be retained when forming (7).

There is also a convenient pair-only formula. Put

    s=<n,0|(h_v tensor I+I tensor h_v)^+|n,0>/zeta,
    h_v=H_v-e_v.

Then

    K4port,e=-s B_e^2+{A_e,B_e}/2.                   (9)

The manager independently proposed (9), and the literal pair calculation
checks it. The elementary clock spectral sum computes s with positive
terms and no many-cell inverse.

## 4. Mixed and field terms: exact inclusion-exclusion

F does not change charged-head status. A weighted order-four mixed word
contains two ports. Distinct edges cannot remove each other's charged
pair on an open triple or on M=3. Its two ports must be the same edge.
A field on a disjoint spectator cell cancels against normalization,
as required by additivity of the canonical effective operator. Thus

    K4mixed,012 = K4mixed,01 tensor I
                         + I tensor K4mixed,12,
    K4field,012 = sum_(x=0)^2 K4field,x.             (10)

Here K4mixed,e contains the actual field on both endpoint cells, including
source distortion and charged-denominator shifts. The one-cell field-square
term contains the attractive logical readout interaction already derived
in the preceding note.

An important subtraction convention follows. If `K4_01` and `K4_12`
mean the **complete** two-cell coefficients including their field square,
then

    C_012 = K4_012-K4_01 tensor I-I tensor K4_12
                      +I tensor K4field,1 tensor I.  (11)

Without the last term, the middle cell's field-square coefficient is
subtracted twice and the remainder is not just the connected port term.
An equivalent clean convention is to place port/mixed coefficients on
edges and field-square coefficients once on sites.

## 5. Periodic three cells and other small rings

For a periodic M=3 ring with oriented edges 01,12,20, every two-edge set
is an open wedge. Through fourth order the complete ring coefficient is

    K4_ring3 = sum_edges [K4port,e+chi K4mixed,e(unit chi)]
                  +sum_(three wedges) C_wedge
                  +chi^2 sum_sites K4field,x(unit chi).            (12)

There is **no additional three-edge winding term at order four**. All
three edges first can enter a returning connected word at even order six.
The ring still has the three genuine wedge corrections in (12); dropping
them because each occupies the whole short ring would be incorrect.

The auditor also computed an independent n=1 literal witness: the sixth
coefficient's three-edge inclusion-exclusion has nonzero centered norm
`1.43722546467e-12`, well above its Hermiticity residual. This establishes
an actual small-ring sixth-order correction at that diagnostic, not a
value or nonvanishing certificate for n=2. Consequently even a resolved
M3 sixth-order residual would not automatically be a bulk sixth-order
coefficient. See [the independent audit data](../auditor/m3_audit_checks.json).

Other small rings must not be folded into this statement. On M=2 the two
oriented edges have the same endpoints, and cross-edge second-order
returns are possible; Team D measured those separately. On M=4, four
different edges at fourth order are kinematically possible: create pairs
on disjoint edges, then annihilate on the alternate matching. Such winding
words require separate treatment. The M=3 simplification is not a rule
for every finite ring.

For n>=1, different M=3 ports have incompatible endpoint requirements
on their shared cell: one requires clock position 0, the other n. Hence
`V_e V_f=0` for distinct edges, while `V_e^3=2V_e`. It follows that

    V^3=2V,      ||V||=sqrt(2)                       (13)

on the nonzero port subspace. This sharper norm is useful for a finite-M3
analytic-radius estimate. It does not remain a size-independent global
port norm on longer chains with disjoint edges, and it does not establish
thermodynamic elimination.

## 6. Numerical result at the fixed Team D point

The point is exactly

    n=2, q=.5,w=.8,D=1,Delta=.5,g=.1,t_d=.01,
    chi=2.5e-9; phiA=pi/4,phiB=0,psiA=pi,psiB=pi/2.

Neither n nor any coefficient is changed with size or lambda. The two
trial Hamiltonians use lambda=.1 and .05, with `h_L=lambda^2 chi`.
These values have no transferred rigorous ground-sector certificate.

At this point `Tr R_v=1.66363629474603` and `s=33.0337705010781`.
The computed norms are:

| operator, before physical lambda^4 factor | vacuum-subtracted norm |
|---|---:|
| one open connected wedge C_012 | 2.77785192165e-8 |
| sum of three connected wedges on M=3 | 7.33981909219e-8 |
| complete M=3 K4 including edge, mixed and field terms | 1.90188907554e-7 |

The open connected quartic full-Fock norm is `1.46496950736e-9` and
the residual beyond scalar/quadratic/quartic is `2.67021210408e-14`.
These are retained in the full matrix. The complete physical ring
fourth-order correction has norm `1.90188907554e-11` at lambda=.1 and
`1.18868067221e-12` at lambda=.05.

The bulk connected-support budget is a different quantity from the
finite-ring operator norm. Write the repeated edge coefficient as
`E4=K4port+chi K4mixed`, the open triple as C, and the site field-square
as F4; center each completed coefficient by its own vacuum scalar. Then

    ||Phi4||_0 <= 2||E4_centered||+3||C_centered||+||F4_centered||
                 =3.45539258829412e-7.               (14)

The edge, triple and site contributions before their incidence factors
are respectively `1.31101850589e-7`, `2.77785192165e-8`, and
`1.65739337828e-18`. This is a full-Fock local-norm bound for the bulk
decomposition. Relative to the **vacuum-extracted** K2 minimum velocity,
the physical ratio `lambda^2 ||Phi4||_0/v2_min` is 0.729426 at lambda=.1
and 0.182357 at lambda=.05. These are not dressed-velocity or CAR
coefficient bounds. They show why a smaller global M3 norm obtained after
cancellations cannot replace the local budget needed for thermodynamic
control.

Do not interpret a quartic/higher split of the periodic 64-state matrix
as a bulk local-degree expansion. An ordinary physical tensor operator
crossing the periodic cut carries Jordan-Wigner parity strings when
expanded in one global ordered CAR basis. Those boundary strings can
produce large cancelling quartic and higher-degree pieces. The full
Hermitian matrix and its centered norm are the matching observables.

## 7. Verification and the literal-spectrum comparison

[connected_fourth.py](connected_fourth.py) first compares the factorized
open-three-cell formula with the complete n=1, 3,136-state literal
coefficient at a diagnostic chi=.2. Its full K4 error is `2.17e-18`,
the corrected inclusion-exclusion error is `2.82e-18`, and separate
mixed-spectator and field-additivity errors are below `4.2e-17`.
The auditor independently checked both an open n=1 triple and a triangle
by a wave-operator recursion, and independently assembled the n=2 ring
using tuple-based physical tensor embeddings.

The n=2 computation then uses only the 2,448-state pair solve and 64-state
matrix products. The measured total runtime, including the n=1 test and
full Fock decompositions, was 0.365 seconds. Results and source hashes are
in [connected_fourth.json](connected_fourth.json); full raw and centered
K2/K4 matrices and each constituent are in
[connected_fourth_matrices.npz](connected_fourth_matrices.npz).

For each fixed lambda, the direct comparison to Team D's measured
positive-overlap matrix must be

    Delta6(lambda)=H_polar,centered(lambda)
                      -lambda^2 K2_centered-lambda^4 K4_centered.  (15)

Use the arbitrary-precision K2 record for that comparison, retaining all
Fock terms; each full operator's own vacuum scalar is subtracted only
after assembly. Record the raw scalar comparison separately, code overlap,
eigenpair/orthogonality residuals, charge-sector spectral errors, and the
absolute norm of (15). A claimed sixth-order scaling requires those
differences to exceed the propagated numerical floor at both lambdas.

The matching worker completed this comparison using Team D's accepted
QR/Rayleigh-Ritz-polished run, IAS job **17797422**, with successful
allocation/exit and frame checks. Its results are:

| lambda | error using full K2 | error using full K2+K4 | diagnostic 100-times-residual floor |
|---:|---:|---:|---:|
| .1 | 1.90780329025e-11 | 5.92518508846e-14 | 9.98339541047e-13 |
| .05 | 1.18960845545e-12 | 1.02578172611e-15 | 9.31111003784e-13 |

The complete K4 accounts for the measured fourth-order discrepancy.
Both remaining matrix differences are below that explicitly diagnostic
resolution floor, so these data **do not resolve a sixth-order remainder
or certify its scaling**. The floor is not an interval bound on the
canonical matrix. Full conventions, residuals, source hashes and the
comparison are saved in [threecell_budget.json](../matching/threecell_budget.json).

A higher-precision fixed-size sixth-order audit, with the M3 wrapping
piece separated, is the next useful calculation. No further job was
launched for this checkpoint. The finite-order comparison does not give
a rigorous all-order remainder bound or an all-scale CFT theorem.
