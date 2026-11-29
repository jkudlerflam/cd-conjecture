# Three-flavour reachable controls and the real-carrier cancellation lemma

2026-11-28. **[Proved local leading-order algebra; exact finite checks.]**
Researcher `/root/alternate_routes`, GPT-6 Astra / Max. The manager and
this researcher independently derived the gauge/source argument below;
`/root/independent_audit` separately confirmed its operator and source
signs, including the minus sign in the cross-cell hopping. This is an
all-n statement about one leading coefficient, not an all-n band or
microscopic CFT theorem.

## 1. Onsite cancellation with equal real carriers

Fix finite n, the literal seven-state alphabet and rules in
[the n=2 audit](SEVEN_STATE_AUDIT.md). Assume equal A and B carrier gaps,
the same real scalar hopping graph after the gauge below, the real
conversion and equal-magnitude port

```
lambda (|B,A><W,W| - |A,B><W,W|) + h.c.
```

The background fields/swaps are of order
`tau=lambda² g² |v_n v_0|²` and are omitted in computing the displayed
unperturbed carrier resolvent. Their direct first-order projection is
added afterwards. Contributions involving both them and virtual
carriers are higher orders; they are not discarded in a thermodynamic
claim, because no such claim is made here.

In a charged cell, write a physical word as

```
L_(b0) ... L_(b(j-1)) s R_(bj) ... R_(b(n-1)).
```

Change the phase of an A word by `(-1)^(b0+...+b(j-1))`; leave B and W
words unchanged. The literal A hop has factor `-(-1)^b_j`, so the
transformed A and B hops both have amplitude -1. The literal conversion
`B,R0 -> A,R1` at clock position i becomes

```
|A,i><B,i| tensor f_i†,
```

where the f_i are ordinary Jordan-Wigner fermions on the payload: their
prefix sign is exactly the phase of the transformed A word. The reverse
conversion is `|B,i><A,i| tensor f_i`.

The port touches the last head position n of the left cell and the first
head position 0 of the right cell. Let `P_L=(-1)^(N_L)` on the left
payload. Including its necessary source gauge, the port becomes

```
lambda v_n v_0 [|B,A> tensor I - |A,B> tensor P_L],
```

with the common position source `|n,0>`. Dropping this P_L would lose
the intercell CAR signs.

Let `C` denote the common real symmetric positive scalar carrier, so the
charged resolvents exist above the vacuum energy, and let

```
R=(C tensor I+I tensor C)^(-1),
x=R|n,0>,
U_i=(|i><i| tensor I)x, V_i=(I tensor |i><i|)x.
```

Two conversions on the left cell have the real symmetric kernel
`K^L_ij=U_i^T R U_j`. The BA source component gives `f_i f_j†`;
the AB component gives `P_L f_i† f_j P_L=f_i† f_j`. Therefore

```
sum_ij K^L_ij (f_i f_j†+f_i† f_j)
 = Tr(K^L) I + sum_ij (K^L_ij-K^L_ji) f_i† f_j
 = Tr(K^L) I.
```

The right-cell contribution is the same identity with
`K^R_ij=V_i^T R V_j`; P_L commutes with right-cell operators. Thus
**every same-cell contribution at order lambda² g² is scalar for every
finite n under these hypotheses**. It is not an n=2 accident.

With one conversion in each cell, the port switches between BA and AB.
The source parity converts the raw commuting left/right payload
operators into the global CAR operators
`c_L=f tensor I`, `c_R=P_L tensor f`. The two conversion orders give

```
T_ij = -2 U_i^T R V_j
```

in units tau. This is the scalar hopping used in both finite seed
certificates. The overall minus sign is the second-order port Schur
coefficient `-V† R(g) V`; its g² resolvent coefficient has positive sign.

The hypotheses matter. Unequal carrier graphs or gaps generally give
different same-cell kernels. With a complex common carrier, Hermiticity
only gives `K_ji=conj(K_ij)`, which does not imply the transpose
cancellation above. Unequal port weights also leave a quadratic
response. This lemma does not transfer to the single-express d8 trial
or the looped d9 models without a new calculation.

The script [n3_controls.py](n3_controls.py) checks the literal gauge on
n=1,...,6 words, including the source phase. At n=3 it separately
computes the exact rational kernels, verifies the onsite identity on
the entire 8-state payload Fock space, and verifies the source-parity
cross term against global CAR on all 64 two-cell payload states. The
underlying proof works for every finite n; these finite checks do not
replace it. The n=3 kernel traces are

```
Tr K^L=234727397/19166400000,
Tr K^R=990453797/19166400000.
```

The two traces need not agree. Each is separately a scalar contribution.

## 2. The n=3 candidate belongs to the actual six-control family

The three-bit unbiased clock has endpoint probability
`p=(5-sqrt(5))/20`. Its field and swap projections are

```
gamma = (1-p,1/2,p),
M_ii = mu+eta gamma_i,
M_01 = (1/2)kappaL+p kappaR,
M_12 = p kappaL+(1/2)kappaR,
M_02 = 0.
```

All four off-diagonal real parameters are genuine physical controls:
kappaL and kappaR multiply the left- and right-background swaps
independently. The linear map is invertible because

```
det [[1/2,p],[p,1/2]] = (7+sqrt(5))/40 > 0.
```

Team A's candidate has

```
diag M = (-.025212,-.033668,-.042124),
M_01 = -.022573+.000002 i,
M_12 =  .012062+.000004 i,
M_02 = 0.
```

These decimals are exact terminating rationals. Their diagonal is
`m I+z diag(1,0,-1)` with `m=-8417/250000`, `z=1057/125000`.
The required physical normalized controls are exactly

```
eta = (5-sqrt(5)) z,
mu  = m-eta/2,
kappaL = [(1/2)M_01-p M_12]/(1/4-p²),
kappaR = [(1/2)M_12-p M_01]/(1/4-p²).
```

Their approximate values are

```
mu     = -.045353904591130895,
eta    =  .023371809182261775,
kappaL = -.056099316004715585 + .0000019368137895451874 i,
kappaR =  .039629469594579206 + .0000074646778345456075 i.
```

The exact `Q(sqrt(5))` reconstruction is recorded in
[n3_controls.json](n3_controls.json). Equal left/right swaps would force
M_01=M_12 and cannot realize this candidate. No general Hermitian 3x3
readout is assumed; its missing long off-diagonal and diagonal-curvature
direction remain missing.

The actual physical weak coefficients multiply the common factor

```
tau=lambda² g² p²=lambda² g² (3-sqrt(5))/40.
```

All microscopic coefficients must be fixed before the chain length
limit. No choice of finite g and lambda or thermodynamic error bound
is certified by the finite symbol alone.

Team B's dedicated auditor independently reconstructed the exact sextic
and certified six simple roots and separation of all 21 unordered
pair sums. That certificate is recorded in the team's audit folder;
this contribution's n3 check concerns accessible controls and the
onsite response, rather than duplicating its root calculation. The
original candidate snapshot is retained under
[inputs/team_a_n3_snapshot.json](inputs/team_a_n3_snapshot.json), with
its original source path and SHA-256 in n3_controls.json.

## 3. Simplicity and the failed bounded probe

This improves the physical alphabet, but does not establish an easier
coefficient schedule. With hopping normalized to one, the restricted
ambient literal family has ten relative real controls:
`nu, Delta, g, lambda, mu, eta, Re kappaL, Im kappaL, Re kappaR, Im kappaR`.
The mass-two and selected-length prescriptions impose additional
equalities. Optional grammar penalties are not included in this count.

In the stated Hermitian matrix-unit basis there are six real hopping
monomials, two real port monomials, one real conversion monomial, four
real Hermitian swap monomials, and five onsite projectors: **18 literal
Hermitian monomials**, after placing onsite terms once and removing the
constant. Equivalently there are 22 directed off-diagonal matrix units
and five nonzero onsite projector terms, with complex coefficients on
the swaps. These are basis-specific literal counts; grouping shared
coefficients does not reduce them.

At the proposed normalized n3 point the background Hermitian
coefficients alone have largest-to-smallest magnitude about 28,965,
using `mu+eta`, `mu`, and the real/imaginary parts of kappaL/R. The total
microscopic ratio also includes 1, nu, Delta, g, lambda and tau and is
not a number until those are fixed. Tiny imaginary parts are one tested
choice; neither their necessity nor an optimal robust region has been
proved. Team A's small certified six-control box is sufficient, not an
estimate of the necessary tuning precision.

Before Team A supplied this point, a single bounded 0.33-second probe
tested 2,000 matched-swap and 2,000 independent-swap points on a fixed
rational parameter grid and 256 momenta. It saw at most four sign
changes. [n3_probe.py](n3_probe.py) and [n3_probe.json](n3_probe.json)
preserve the exact search scope. The subsequent six-root certificate
**supersedes any inference from that failed search**: the probe missed
a real accessible point. A sign scan is neither an exact root counter
nor a no-go proof. No larger blind search was launched.

The current substantive conclusion is an independently checked finite
three-flavour leading-band route at physical d=7. An arbitrary-n band
mechanism, volume-uniform finite-coupling matching, dressed momentum
margins, ground-sector selection and unitary compact-CFT identification
are separate remaining steps. No n=4 computation or all-n inference is
made in this checkpoint.
