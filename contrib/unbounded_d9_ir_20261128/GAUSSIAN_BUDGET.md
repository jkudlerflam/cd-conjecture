# A relative forward-interaction budget without a velocity-ratio loss

2026-11-28. **[Proved finite Gaussian statement; independently checked by
`/root/auditor`, AI assistance gpt-6-astra / max.]** This is a finite matrix
and Gaussian-field result. Its use for the microscopic modified d=9 model
requires the missing exact matching and RG input described below.

## Precise statement

Let there be n right- and n left-moving chiral fields, with chirality
matrix J=diag(+1,...,+1,-1,...,-1). The ordering may be permuted together
with the fields. Let V0=diag(|v_1|,...,|v_(2n)|)>0 contain the **physical**
free Bloch slopes, in one common coordinate convention. More generally the
argument permits any V0>0 commuting with J. Put V=V0+E, where E is the
actual real symmetric forward-interaction matrix, and define

    eta = ||V0^(-1/2) E V0^(-1/2)|| < 1.

Use H_G=(4pi)^(-1) integral dx (partial_x phi)^T V (partial_x phi),
with a fermion normalized as exp(i phi_a). The equal-time covariance and
vertex dimensions in this Gaussian theory are

    A = V^(1/2) J V^(1/2),
    G = V^(-1/2) |A| V^(-1/2),
    x(ell) = ell^T G ell / 2.

Then, in matrix order,

    sqrt((1-eta)/(1+eta)) I <= G
       <= sqrt((1+eta)/(1-eta)) I.                 (1)

In particular

    ||G-I|| <= sqrt((1+eta)/(1-eta))-1.             (2)

There is no factor max(v_a)/min(v_a) in these bounds. The smallness of the
**relative** matrix remains essential: a fixed absolute interaction can
still overwhelm a vanishing physical velocity.

## Direct proof

The definition of eta gives (1-eta)V0 <= V <= (1+eta)V0, proving V>0.
Since JV0J=V0, the same two bounds hold for JVJ. Direct multiplication
gives the Riccati identity

    G V G = V^(-1/2) A^2 V^(-1/2) = J V J.         (3)

G is positive. For a unit eigenvector u of G with eigenvalue z>0,

    z^2 = (u^T J V J u)/(u^T V u).

Bounding numerator and denominator by the common reference quadratic form
u^T V0 u puts z^2 between (1-eta)/(1+eta) and its reciprocal. This proves
(1) and (2). It also follows directly that GJG=J: write
V^(-1/2) J V^(-1/2)=A^(-1) and use |A| A^(-1) |A|=A.
These identities do not involve a congruence-eigenvalue velocity proxy.

The bound is sharp as a statement about all such matrices. For two
opposite chiralities, V0=v I and E=v[[0,t],[t,0]], the eigenvalues of G
are exactly sqrt((1+t)/(1-t)) and its reciprocal, with eta=|t|.

## Complete higher-vertex consequence

Exact microscopic charge conservation makes allowed local fermionic
vertices neutral: sum_a ell_a=0, with integer ell. At the free point their
dimensions are ||ell||^2/2. Nonzero neutral vectors have even squared norm;
the norm-two and norm-four cases are the bilinear and quartic channels,
respectively. Their nonforward parts require momentum analysis. Currents
and current products have ell=0 and are already in the Gaussian sector.

Every integer vector with ||ell||^2>=6 obeys

    x(ell) >= 3 sqrt((1-eta)/(1+eta)).              (4)

Thus eta<=11/61 guarantees x>=5/2 for this entire infinite set. The weaker
eta<5/13 guarantees x>2. Descendants gain positive integer dimensions.
This is a statement about the given Gaussian theory, not about unbounded
RG evolution of an unspecified microscopic coupling.

## Using the actual generated forward terms

In the convention rho_a=J_a partial_x phi_a/(2pi), if a normal-ordered
quartic projection contains Gamma_ab;ab rho_a rho_b for a<b, its
off-diagonal forward-matrix contribution is

    E_ab = J_a J_b Gamma_ab;ab/(2pi),   a != b.     (5)

The pair-index convention is essential: Gamma is the coefficient of the
restricted unordered-pair sum, with no hidden extra factor 1/4. Actual
self-energy and velocity corrections must also be included where needed.
The induced diagonal entries cannot simply be set to zero in a fully
matched interacting theory.

For finite-order matching, the earlier full coefficient-one-norm estimate
I and its conservative bound ||E||<=4I imply the sufficient estimate

    eta <= 4I/(W vhat_min),
    W=lambda^2 g^2 zeta D^(-2n-2).

The prior [scale audit](../markerless_uniform_matching_20261118/SCALES_AND_SCOPE.md)
required eta<=1/(48 kappa_v^2) to protect the high integer vertices.
Equation (4) replaces that Gaussian-only condition by eta<=11/61.
This improvement neither removes the factors D^(2n+2) in the conversion
tail nor certifies a less hierarchical microscopic parameter region.

## Conditions that remain separate

The norm-two and norm-four nonforward channels need positive **dressed**
momentum margins. Their actual amplitudes must remain controlled until
oscillations cut off their running. The finite-order normal form has an
unprojected auxiliary coupling; (1) does not eliminate it. In particular,
small errors in an interaction norm, an extensive ground-energy error, or
an overlapping global code spectrum do not establish an all-scale CFT.

To conclude a microscopic compact unitary theory with total Virasoro c=n,
one still needs a volume-independent exact low-energy construction, a
controlled running forward matrix, nonforward cutoff estimates, and the
identification of the resulting infrared fields. All fixed-n coefficients
must be fixed before the thermodynamic limit. Unequal positive velocities
are allowed in the campaign's total-c convention; a common light cone is
an additional property. No such microscopic conclusion is asserted here.
