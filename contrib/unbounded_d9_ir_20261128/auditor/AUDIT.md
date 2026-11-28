# Independent audit of the modified d=9 infrared inputs

2026-11-28. **[Proved finite-dimensional/local statements; independently
checked by communicating AI agents. No independent human review and no
microscopic CFT theorem.]** Auditor: `/root/auditor`, requested and selected
`gpt-6-astra`, reasoning `max`. This worker owns only this subdirectory;
the manager performs Git synchronization and cluster submissions.

The decisive audited results are a sharper Gaussian stability estimate, a
relative endpoint-response estimate for the actual L1 readout, and the
resulting improved mixed field–port bound. I independently assembled the
clock, carrier, Gaussian covariance and branch CAR matrices. The numerical
checks reproduce a nonzero, nearly resonant readout pair-transfer channel
at the team's common four-root diagnostic point. These statements improve
finite-coupling inputs; they do not remove the residual auxiliary coupling
or establish an all-scale renormalization theorem.

## 1. Gaussian stability without a velocity-ratio loss

**[Proved; manager's proposal independently derived here.]** Let `J` be a
diagonal matrix of chiralities, `J^2=I`, and let `V0>0` commute with `J`.
For the application `V0` is diagonal with the physical positive branch
speeds. Put

```text
V = V0 + E,
eta = || V0^(-1/2) E V0^(-1/2) || < 1,
G = V^(-1/2) | V^(1/2) J V^(1/2) | V^(-1/2).
```

Here all matrices are in the same physical chiral-field convention. The
equal-time covariance is `G`: diagonalize the real symmetric matrix
`A=V^(1/2) J V^(1/2)`. In coordinates obtained first by `V^(1/2)` and then
by its orthogonal eigenvectors, the Hamiltonian metric is the identity
and the commutators are the eigenvalues of `A`. Rescaling by their absolute
square roots gives the displayed covariance. This argument also allows
unequal left and right velocities.

The key exact identity is

```text
G V G = V^(-1/2) |A|^2 V^(-1/2) = J V J.
```

For any eigenvector `G u = g u`, positivity and this identity give

```text
g^2 = (u* J V J u)/(u* V u).
```

The relative perturbation condition gives the Loewner bounds
`(1-eta)V0 <= V <= (1+eta)V0`. The same bounds apply to `JVJ`, since
`JV0J=V0`. Therefore

```text
sqrt((1-eta)/(1+eta)) I <= G <= sqrt((1+eta)/(1-eta)) I,
||G-I|| <= sqrt((1+eta)/(1-eta)) - 1.                 (A1)
```

No factor involving `v_max/v_min` occurs. The inequality is sharp: with
one right and one left mover, `V0=I` and
`E=[[0,eta],[eta,0]]`, one obtains

```text
G = [[1,-eta],[-eta,1]] / sqrt(1-eta^2),
```

whose two eigenvalues saturate (A1).

For a vertex `exp(i ell.phi)`, the Gaussian scaling dimension is
`x(ell)=ell^T G ell/2`. Consequently

```text
||ell||^2 >= 6  =>  x(ell) >= 3 sqrt((1-eta)/(1+eta)),
eta <= 11/61   =>  x(ell) >= 5/2.                    (A2)
```

For charge-neutral integer `ell`, the remaining nonzero vectors have
squared norms 2 or 4 and need the separate bilinear/quartic momentum
analysis. The ell=0 forward terms are already in `V`; they have not been
declared absent. Equation (A2) strengthens the previous finite Gaussian
criterion in `markerless_uniform_matching_20261118/SCALES_AND_SCOPE.md`.
It applies to the actual forward matrix once supplied, not to a freely
chosen Gaussian model.

**Normalization audit.** In the convention `psi_a=exp(i phi_a)` and
`[phi_a(x),phi_b(y)]=i pi J_a delta_ab sign(x-y)`, physical density is
`rho_a=J_a partial_x phi_a/(2pi)`. A restricted-pair quartic coefficient
`Gamma_ab;ab` multiplies `rho_a rho_b`, so for `a!=b`

```text
E_ab = J_a J_b Gamma_ab;ab/(2pi).                    (A3)
```

The chirality factors matter for signs of dimension shifts. They do not
change the norm of the relative interaction matrix, because `J` commutes
with `V0`. The initial abbreviated discussion omitted these signs; the
workers exchanged the correction before final artifacts were written.
Quadratic velocity corrections and additional generated forward vertices
still have to be included in `E`.

## 2. Exact endpoint response of the nonconserved readout

**[Proved; derived independently at zero field, then independently checked
for the channels worker's finite-field extension.]** For finite `n>=1`
and `0<q<=1/4`, consider the actual W clock

```text
H_v(h) = -q adjacency(path_(n+1)) - |0><0| + sum_i h_i D_i,
D_i(j,j) = 1_(j>i),      h_i >= 0,      i=0,...,n-1.
```

Let `e` and normalized `v_j>0` be its ground energy and vector; define
`pi_j=v_j^2`, `P_j=sum_(s<=j)pi_s`, and `zeta=(v_0 v_n)^2`.
The potential `U_j=sum_(i<j)h_i` is nondecreasing. Put `r_j=v_(j+1)/v_j`
and `a=-e`. The endpoint and backward recurrences are

```text
r_0=(a-1)/q,
r_j=q/[a+U_(j+1)-q r_(j+1)],      r_n=0.
```

All denominators are positive by the ground-state equation. Backward
induction using monotonicity of `U` gives `r_j>=r_(j+1)`. Min–max gives
`e(h)>=e(0)>-1-q^2`; a two-coordinate trial gives `e(h)<-1` for every
finite field. Hence

```text
0 < r_j <= r_0 < q,       pi_0 >= 1-q^2 > 1/2.       (A4)
```

Write `R=(H_v-e)^+` and `f_i(j)=(R D_i v)_j/v_j`. The normalized
eigenvector derivative is `partial_(h_i) v_j=-v_j f_i(j)`. The centered
source has cumulative current

```text
J_i(j) = -P_min(i,j) [1-P_max(i,j)].
```

Multiplying the ground-state-transformed Poisson equation by `pi_j` and
summing through bond `j` gives

```text
d_i(j) := f_i(j+1)-f_i(j)
         = -J_i(j)/(q v_j v_(j+1)) > 0.              (A5)
```

By (A4), `1-P_j <= v_(j+1)^2/(1-q^2)`. For `j<i`, use also
`v_(i+1)<=q^(i-j)v_(j+1)`. Thus

```text
d_i(j) <= q^(2 max(i-j,0))/(1-q^2),
sum_j d_i(j) <= B_i,
B_i = [n-i+q^2/(1-q^2)]/(1-q^2).                    (A6)
```

Since `sum_j pi_j f_i(j)=0`, exact endpoint identities are

```text
f_i(0) = -sum_j (1-P_j)d_i(j) <= 0,
f_i(n) =  sum_j P_j d_i(j) >= 0,
f_i(0)+f_i(n) = sum_j (2P_j-1)d_i(j) > 0.
```

They prove the finite-field bounds

```text
0 < -partial_(h_i) log zeta <= 2 B_i,
exp[-2 sum_i h_i B_i] <= zeta(h)/zeta(0) <= 1.        (A7)
```

The individual endpoint bounds, needed when neighboring bit words differ,
are `0<=partial_(h_i)log v_0<=B_i` and
`-B_i<=partial_(h_i)log v_n<=0`. A port source is proportional to
`v_n(h_left)v_0(h_right)`, not to the same-word visibility at arbitrary
different fields. Using (A7) alone for those two different words would
miss this distinction. The individual endpoint bounds resolve it.

These estimates avoid division of a vector-norm error by an exponentially
small endpoint amplitude. Their constants grow with `n`, as allowed:
the target quantifier is a separate fixed-coefficient model at each finite
`n`, followed by the thermodynamic limit.

### Consequence for the actual mixed fourth-order operator

Retain the notation of the prior `COEFFICIENTS.md`: `F=chi sum N_L1`,
`h_L=lambda^2 chi`, `beta=sqrt(2 zeta)`, and charged-pair gap `G>=3`.
At zero readout field, let

```text
Bsum = sum_i B_i
     = n(n+1)/[2(1-q^2)] + n q^2/(1-q^2)^2.
```

In each two-cell code column labelled by bit words `(b_left,b_right)`,
the resolvent `R F P` remains in the W-clock sector, independently of
finite `g`. At the only endpoints sampled by the port, its amplitude
relative to `V P` is

```text
chi [sum_i b_left,i f_i(n) + sum_i b_right,i f_i(0)].
```

The first sum lies in `[0,Bsum]`; the second in `[-Bsum,0]`. Their sum
has absolute value at most `Bsum`, not `2 Bsum`. Distinct bit columns
give orthogonal charged target words, including the two orthogonal port
species. Therefore the full code operator obeys

```text
||V R F P|| <= beta |chi| Bsum.                      (A8)
```

This is a full operator bound, not a one-particle matrix element. Combining
(A8) with `||R V P||<=beta/G`, `||F||<=2n|chi|`,
`||F0||<=2n|chi|` and `||A||<=beta^2/G^2` gives

```text
B_mix,new = 8n |chi| zeta/G^2 + 4 |chi| zeta Bsum/G.  (A9)
```

The first part bounds `PVRFRVP` and the folded anticommutator; the second
bounds `PFRVRVP+PVRVRFP`. This improves the previous bound
`8n|chi|zeta/G^2+8n|chi|sqrt(zeta)/(delta G)`. Every term of the
Hermitian fourth-order expression is retained. No altered physical field,
counterterm, conserved-charge substitution, or global spectral projection
is used. The `n=1,2,3` source checks in the JSON output directly enumerate
all bit-column multipliers.

At `n=2,q=.21,G=3`, the old and new bounds divided by `|chi|` are
`.4329900329541578` and `.009903085051629207`, respectively, a factor
`43.72` improvement. The exact endpoint-source norm divided by `|chi|`
is `.16284178807189567`, below the new source bound `.18446762613867745`.
For `n=3` at the same `q,G`, the mixed-bound improvement factor is `168.62`.
These are improvements of sufficient estimates, not measured interaction
suppression or a claim that all other terms are equally improved.

### Exact n=1 warning against absorbing the entire field into a chemical potential

For a single occupied bit the literal W block is
`[[-1,-q],[-q,h]]`. Its ground energy and same-word visibility are exactly

```text
e(h) = [h-1-sqrt((1+h)^2+4q^2)]/2,
zeta(h) = q^2/[(1+h)^2+4q^2].
```

At `s=sqrt(1+4q^2)`,

```text
e(h)-e(0) = gamma h - C h^2 + O(h^3),
gamma=(1-1/s)/2,  C=q^2/s^3,
partial_h log zeta(0) = -2/(1+4q^2) != 0.           (A10)
```

Since `n_bit^2=n_bit`, the isolated n=1 energy correction can indeed be
written as a chemical potential. Its eigenvector and port sources also
change, so that observation does not remove the mixed terms. With
`h=lambda^2 chi`, the first two energy corrections are explicitly of
orders `lambda^2` and `lambda^4`. At `q=.21`, the independently obtained
values are `gamma=.039008947196319366`, `C=.03456257298307091`, and
`partial_h log zeta=-1.7001020061203673`.

## 3. Independent reproduction of an actually generated pair-transfer channel

At the common **numerical leading-band diagnostic**

```text
n=2, q=.21, w=.4, Delta=3, D=8,
t_d=.001/8^2=.000015625, epsilon=1e-8,
W=lambda^2 g^2 zeta D^(-6),  h_L=W epsilon/q^2,
```

the clock inverse assembled here gives

```text
C = [[.04301544648711706, .003169442282011111],
     [.003169442282011111, .0016857579372074657]].
```

The independent current and spectral inverses agree to `2.2e-17` in
matrix norm. The exact induced field-square density term is
`-2 C_01 h_L^2 n_0 n_1`, with attractive coefficient
`-.006338884564022222 h_L^2`.

Writing `c_i(x)=sum_a u_ia exp(i k_a x) psi_a(x)` with **Euclidean
normalized physical** null vectors, set

```text
W_ij(a,b)=u_ia u_jb-u_ib u_ja,
Gamma_ab;cd = -2 h_L^2 sum_(i<j) C_ij W_ij(a,b)^* W_ij(c,d).       (A11)
```

Equation (A11) uses the restricted ordered-pair convention `a<b,c<d`.
There is no additional `1/4`. Expanding a separate 16-dimensional CAR
matrix reproduces the entire six-by-six tensor with error `3.4e-22`.
Orbital diagonal gauge phases cancel, while branch gauge phases transform
the tensor covariantly and leave magnitudes invariant. The auxiliary A
parity gauge does not modify the logical occupation projectors.

The four independently recovered momenta, in increasing order, are

```text
(-2.59646657289635, -.48891053861765,
   .48955391425030, 2.59582319726370).
```

The maximum disagreement with matching worker roots is `2.5e-15`; relative
physical slope disagreement is `3.7e-15`. The smallest normalized physical
speed is `1.2860672176048e-8`; congruence eigenvalues are never used as
velocities. The opposite-pair transfer `(0,3)<-(1,2)` obeys

```text
|k_0+k_3-k_1-k_2|_(mod 2pi) = .00128675126530753,
Gamma_03;12 / h_L^2 = 2.6038214905988943e-7 + 1.5203e-16 i.        (A12)
```

The readout channel is nonzero. Its nearly positive real value is in the
displayed branch gauge; a phase of an off-diagonal vertex alone is not
physical. Its forward contribution, with the convention (A3), has

```text
eta_readout = 6.075271893385248 (h_L^2/W).            (A13)
```

This is only the field-square part of the complete interaction. The
conversion-generated quartic, the remaining port/mixed terms, quadratic
corrections and all higher connected terms remain necessary. In particular
a nonzero momentum mismatch means oscillation beyond its cutoff, not
that the vertex can be erased at the microscopic matching scale.

## 4. Independent Wick and field-counting audit at Team D's diagnostic

The separate accessible point
`n=2,q=.5,w=.8,D=1,Delta=.5,g=.1,t_d=.01,chi=2.5e-9` lies outside the
old `q<=1/4,w<=1/2,Delta=3` selector and charged-gap hypotheses. Matching
worker data in `matching/d_team_point.json` retain its actual gaps and
finite-g order-`lambda^2` tensor. Its extracted four-root quadratic and
one-step Hartree–Fock results are diagnostics, not selected microscopic
ground-state or interacting phase certificates.

I independently checked the full restricted-pair tensor normalization and
Wick signs without using the worker's contraction routine. From its
two-cell free-sea density `D_ij=<c_i^dagger c_j>`, construct the exact
16-state Gaussian density matrix

```text
C=D^T, K=log[(I-C)C^(-1)],
rho=exp[-sum_ij K_ij c_i^dagger c_j]/Z.
```

The eigenvalues of `D` lie strictly between zero and one, so this matrix
is well defined. Reconstruct the quartic operator directly from its
restricted-pair tensor, then evaluate the exact CAR identity

```text
Sigma_ij = Tr rho { [c_i,H_4], c_j^dagger }.          (A14)
```

This agrees with the worker's entire Hartree–Fock bond matrix to operator
norm `1.93e-24`. The exact quartic energy agrees with the separate Wick
formula to `1.25e-24`, while the reconstructed one-body density agrees to
`9.5e-16`. Direct inspection and arithmetic also verify `F=chi diag(gamma)`
is added once per cell: `K2` is generated with `field_scale=0`, and the
repeated-bond on-cell matrix is exactly `h_LL+h_RR`. Adding a field to
both local bond ends and then adding `F` again would overcount it; the
saved implementation does not do that.

This check validates the finite-order self-energy normalization. It does
not bound the difference between a one-step HF Fermi surface and the
exact interacting one. Likewise, a largest single-root shift exceeding a
bare pair-sum margin only fails a sufficient worst-case bound; it cannot
by itself prove a pair resonance, since the signed shifts can cancel.

Independent branch projection also reproduces the direct quartic forward
norm `eta=.0344032105357122`. The strictly smallest pair-sum margin,
`.00594996839761006`, compares `(1,1)` and `(3,3)`. Its contact wedge
vanishes and its nonzero integer charge vector has squared norm 8. It is
not a marginal norm-squared-4 quartet. The three four-distinct-branch
quartet mismatches are `.107577489972861`, `.113527458370472`, and
`2.35653539871661`; the first is the appropriate smallest marginal
quartet cutoff at this extracted quadratic point. Repeated-branch
processes with derivatives and higher vertices still exist; the Gaussian
dimension bound, where applicable, treats them separately. None of these
finite-order margins is asserted to equal the exact dressed margin.

## 5. Scope and pitfalls checked

| Audit issue | Finding |
|---|---|
| Gaussian velocity hierarchy | The extra condition-number factor in the older estimate is unnecessary; (A1)–(A2) are rigorous improvements for a supplied Gaussian matrix. |
| L1 readout treated as conserved charge | Invalid for this model; (A7)–(A12) explicitly retain clock, source and interaction distortion. The original mobile Q-field repair does not transfer. |
| Static root perturbation | A bound `||Sigma||<Delta` alone does not preserve a simple branch separated by `Delta`; require `||Sigma||<Delta/2` or an explicit retained isolation assumption. The manager incorporated this correction. |
| Source visibility | Same-word `zeta(h)` cannot replace the two independently dressed endpoints of neighboring different words; (A8) addresses the actual source. |
| Entire code as a globally isolated low band | No volume-independent global spectral contour is provided. Extensive code and auxiliary energy intervals can overlap even in a decoupled example. Local finite-order estimates remain valid; exact global Kato elimination cannot be inferred. |
| Higher orders | The fourth-order normal form has an unprojected order-`lambda^5` residual. Its even code projection starts later, but projection alone does not eliminate the auxiliary coupling. |
| Fixed coefficients and all-n quantifiers | All choices may depend on fixed finite `n`, never on cell count. The new constants need not be bounded in `n`; none supplies an all-n IR theorem. |
| Sector selection and central charge | The existing selector concerns compatible rings and frozen translated vacua. Those vacua and incompatible-size defects are not extra conformal modes. |

For the static root statement, if a tracked reference eigenvalue has
`|e'(k)|>=s`, another band is separated by `Delta`,
`||Sigma||<=epsilon_0<Delta/2`, `||Sigma'||<=epsilon_1`, and
`||H'||<=H1`, the Davis–Kahan derivative budget is
`epsilon_1+2 H1 epsilon_0/(Delta-epsilon_0)`. Retaining endpoint signs,
the complementary nonzero-band margin and a positive derivative margin
gives a unique continued root with shift at most `epsilon_0/s`.
Four-root pair-sum comparisons then lose at most `4 epsilon_0/s`.
These are deterministic static matrix facts. They require a controlled
static self-energy before they can be used for interacting dressed Fermi
momenta; the finite-order normal form alone does not provide that input.

## 6. Reproduction and remaining claim

Run from the repository root with numpy and scipy:

```sh
/tmp/quartet-20261125-venv/bin/python contrib/unbounded_d9_ir_20261128/auditor/audit_checks.py
```

The recorded run used numpy 2.5.5 and scipy 1.18.1, one numerical worker,
and about 0.02 seconds. It writes [audit_checks.json](audit_checks.json),
including full tensors, precision residuals, finite-field endpoint checks,
source-norm improvements, and hashes. The largest independently inverted
matrix is the 36-dimensional two-carrier matrix. No sustained Mac
calculation, cluster submission, global code elimination, or central-charge
fit was performed by this worker. The clock/covariance proofs are exact;
the displayed decimal diagnostic point is not an interval certificate.

The manager may safely use (A1), (A9) and the verified channel as improved
finite-coupling matching inputs. The missing assertion remains an exact,
volume-independent low-energy integration and RG construction controlling
the auxiliary residual, all generated forward terms, dressed momenta and
oscillatory cutoffs at fixed microscopic coefficients. A unitary compact
Virasoro CFT and microscopic unbounded central charge are not established
by this audit.
