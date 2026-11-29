# Independent audit of complete three-cell fourth-order matching

2026-11-29 UTC. **[Proved finite-order identities and finite-cluster gap;
independent numerical reproductions; no microscopic infrared theorem.]**
Auditor `/root/auditor`, GPT-6 Astra / Max. The channels worker derived
the tensor reduction; this auditor independently derived it, simplified
its clock factor, and checked it against a separate canonical wave-operator
recursion. The full n=2 comparison uses existing IAS data, not another
microscopic computation. No independent human review is implied.

The complete centered 64-state fourth-order matrix has norm
`1.90188907553e-7`. Including it changes the polished literal comparison
errors from `1.90780e-11` to `5.92519e-14` at lambda=.1, and from
`1.18961e-12` to `1.02578e-15` at lambda=.05. The remaining errors are
below the adopted empirical resolution floors. Thus the calculation
checks the complete fourth-order matching; it does not resolve a
sixth-order asymptotic coefficient or establish interacting criticality.

## 1. Fixed model, code and expansion

The target of this follow-up is the exact even charged-head sector of
the modified physical d=9 model, with three n=2 cells on a periodic
physical ring of nine sites. All 84,672 literal states and all 64 code
Fock states are retained in Team D's microscopic calculation. Its fixed
parameters are

```text
q=1/2, w=4/5, D=1, Delta=1/2, g=1/10, t_d=1/100,
phi_A=pi/4, phi_B=0, psi_A=pi, psi_B=pi/2,
chi=2.5e-9,   h_L=lambda^2 chi,   lambda=.1 or .05.
```

Each lambda denotes a different fixed Hamiltonian; it is not adjusted
with physical chain length. The same q,w,D,Delta,g,t_d,chi and phases are
used at M2 and M3. This diagnostic violates the old selector's q,w,Delta
hypotheses, so the selector theorem is not imported.

Let `H0` contain finite g exactly and subtract three zero-field W-clock
ground energies. Let `P` be the orthonormal product W-clock code and
`R=Q H0^(-1)Q`. The finite-cluster positive-overlap canonical expansion is

```text
H_eff(lambda)=lambda^2 K2 + lambda^4 K4 + O(lambda^6).
```

The normal form here is a finite-cluster identity. The underlying local
pieces are useful beyond M3; the full M3 ring operator norm is not a
volume-independent interaction norm.

## 2. Odd orders, return words and the meaning of winding

**[Proved.]** Define the unitary
`U=exp(i pi N_charged/2)`, where the count includes all A,B,XA,XB heads.
Every port creates or removes exactly two charged heads, while H0 and
the readout preserve their number. Thus

```text
U H0 U^dagger=H0,  U F U^dagger=F,  U V U^dagger=-V,  UP=P.
```

This is the precise meaning of multiplying each charged head by i. The
unitary need not square to identity on the full Hilbert space; its
conjugation identity and identity action on P suffice. The canonical
frame is equivariant under this unitary, so the projected formal series
is even in lambda on every topology. For a finite isolated cluster this
is also the parity of its analytic canonical effective matrix. It does
not presume an isolated thermodynamic code band.

For three cells there is a stronger kinematic statement. Starting with
charged-status pattern 000, a first port produces 110, 011 or 101. Only
the same edge can act next: every other edge has one charged and one W
head. H0, R and F preserve the charged-status pattern. Consequently any
returning port word is of the form

```text
e1 e1 e2 e2 ... er er.
```

At fourth order there is either one edge used four times or two edges
used twice each. An order-three triangle word is forbidden, even though
the weaker graph-incidence parity condition alone would permit it.
There is no all-three-edge term at fourth order. This statement includes
the wrapping edge (2,0) with its physical orientation.

By a **cycle-specific** term we mean a coefficient involving all three
distinct triangle edges, beyond the embedded one-edge and two-edge
terms. Merely using the edge drawn across a chosen cut is not this
definition of winding. The first allowed cycle-specific order is six,
with words such as `a a b b c c`. The fixed n=2 cycle-specific K6
coefficient is not evaluated in this audit.

There is an actual numerical sixth-order witness at n=1. At
q=.21,w=.4,D=2,Delta=3,g=.13,t_d=.08, matched n=1 phases and chi=0,
a separate canonical sixth-order recursion on all 3,136 literal states
gives

```text
W6=K6(abc)-K6(ab)-K6(ac)-K6(bc)+K6(a)+K6(b)+K6(c),
||W6||=4.76202155151e-6,
||W6-W6_00 I||=1.43722546467e-12.
```

The maximum canonical Hermiticity residual is `1.35e-19`; the odd third
and fifth coefficients are zero. This provides a resolved numerical
nonconstant six-port witness in that n=1 member, not an all-n or n=2
nonvanishing theorem. The finite-dimensional metric expansion used for
K6 is saved explicitly in the script.

## 3. Exact port norm on the three-cell sector

**[Proved for n>=1.]** Write `S_e` for the full W-clock source subspace
of an oriented port: its left clock must be at n and its right clock
at zero. Distinct triangle edges demand contradictory clock positions
at their shared cell. Therefore their source subspaces are orthogonal.
Their charged target spaces have different charged-status patterns and
are also orthogonal. Each port maps a source into its two orthogonal
charged species with singular value sqrt(2).

On the even three-cell sector, the full port operator is therefore a
direct sum of sqrt(2) off-diagonal two-level blocks and a kernel:

```text
||V_a+V_b+V_c||=sqrt(2),        V^3=2V.               (M1)
```

This concerns the full microscopic sector, not just `VP`. Charged-head
conversions under H0 do not alter the operator-norm statement. The n>=1
condition is essential: at n=0 the clock endpoints coincide and these
source spaces need not be orthogonal. The independent n=1 open and
periodic literal matrices satisfy `V^3-2V=0` entrywise.

## 4. Exact connected coefficient from two-cell matrices

For a single edge e define the complete logical operators

```text
B_e=P V_e R V_e P,       A_e=P V_e R^2 V_e P,
alpha=v_0 v_n,          R_v=(H_v-e_v)^+.
```

Their pair matrices include finite g and every logical occupation. No
one-particle restriction or g expansion is made. The returned vector
`Y_e=V_e R V_e P` has W clocks fixed at `(n,0)` on the two cells and
amplitude `B_e/alpha`; spectator clocks remain in v.

For adjacent edges e,f, the outer cells in `Y_e^dagger R Y_f` have a
ground-clock vector on one side of the matrix element. Hence only the
shared clock can be excited in the middle inverse. This gives

```text
Y_e^dagger R Y_f = r B_e B_f,
r=(R_v)_(0,n)/alpha.
```

Including both orderings and both folded normalization terms, the exact
connected fourth-order coefficient is

```text
C_(e,f) = -r {B_e,B_f}
            +{A_e,B_f}/2+{A_f,B_e}/2.               (M2)
```

Here all operators are embedded as physical bit tensor matrices with
the indicated edge orientation. Equation (M2) is valid for all finite n
under the original local gap hypotheses, and for the present diagnostic
whenever its actual local inverses exist. The finite-cluster certificate
in section 6 verifies the required positivity at this point.

**Independent clock simplification.** The endpoint cofactor of the
tridiagonal clock is constant:

```text
[(H_v-z)^(-1)]_(0,n)=q^n/det(H_v-z).
```

Expand around `z=e_v`, writing the other clock gaps as `Delta_j>0`.
Its pole is `-alpha/(z-e_v)` and its constant term is
`-alpha sum_j 1/Delta_j`. Therefore

```text
r=-Tr R_v=-sum_(j>0) 1/(e_j-e_v)<0.                 (M3)
```

This avoids dividing a tiny numerical endpoint inverse by a tiny alpha.
At the diagnostic, `r=-1.663636294746029`. The independently evaluated
endpoint ratio and spectral trace agree to `6.7e-16`.

### Complete fourth order and the field-counting correction

There are no connected three-cell mixed field–port terms at this order.
Two port insertions must use the same edge. A spectator field contributes
`A_e F_s` in the direct term and its negative in the folded term; the
cross terms vanish by orthogonal spectator clock excitations. The field
square is additive over cells for the same reason.

Consequently, on either the open path or the triangle,

```text
K4 = sum_edges (K4_port,e + chi K4_mixed,e)
        + sum_incident_edge_pairs C_(e,f)
        + chi^2 sum_cells K4_field,cell.             (M4)
```

If full two-cell K4 matrices are used instead, the open-path sum counts
the middle cell's field square twice. The connected inclusion–exclusion
formula must be

```text
C_(a,b)=K4_open3-K4_pair,a-K4_pair,b+chi^2 K4_field,middle.
```

On the triangle, every site is counted twice by the three pair matrices;
subtract one full sum of cell field-square terms. The independent n=1
control uses chi=.2, so this error is visible: omitting the correction
would produce errors `.00138250` on the open path and `.00414751` on
the triangle, instead of the observed approximately `3e-18` residuals.

## 5. Independent matrix checks and polished literal comparison

The auditor's code imports only the literal basis/Hamiltonian assembly
and performs its own wave-operator recursion, pair resolvent contractions,
clock diagonalization and oriented tensor embedding. It does not call
the channels worker's fourth-order implementation.

On the full n=1 3,136-state literal open and periodic controls, the
canonical wave-operator recursion and (M2)–(M4) agree in full matrix norm
to `3.1e-18`; their centered matrices agree to `4.4e-18`. All Fock sectors
are used. At n=2, the largest inverse is only the complete 2,448-state
two-cell inverse, followed by 64-state tensor operations. The n=2 M3
84,672-state inverse is never formed on the Mac.

The independently rebuilt n=2 result agrees with the channels worker's
entire centered ring matrix to `5.21e-18`, and with its connected sum
to `4.50e-19`. Its relevant norms are

```text
||K4_ring-centered|| = 1.9018890755328668e-7,
||sum C_(e,f)-centered|| = 7.339819092185303e-8.
```

For orientation, dividing their physical lambda^4 strengths by the
physical slow cell velocity `lambda^2 * 4.73714e-9` gives approximately
`.4015` and `.1549` at lambda=.1, respectively; each ratio is four times
smaller at lambda=.05. These are finite-ring matrix-to-velocity diagnostic
ratios, not projected forward couplings or thermodynamic local bounds.

The independently checked literal input is IAS job **17797422**, state
`COMPLETED`, exit `0:0`, elapsed 82 seconds, one CPU and 4 GB. The accepted
files record QR of all requested eigenvectors, Hermitian Rayleigh–Ritz
diagonalization and then trimming to the code rank. The worst final low
basis Gram errors are `3.0e-13` and `3.3e-13`. The previous unpolished
run is not used for this canonical comparison: normalizing the square
code overlap to a unitary polar matrix does not itself repair a
nonorthonormal Ritz basis.

Each effective matrix is centered by its own vacuum diagonal. The full
high-precision K2 is retained, with field included once per cell.

| lambda | Error with complete K2 | Error with complete K2+K4 | Empirical 100-times-residual floor |
|---:|---:|---:|---:|
| .1 | 1.90780329025e-11 | 5.92518510169e-14 | 9.9834e-13 |
| .05 | 1.18960845545e-12 | 1.02578171817e-15 | 9.3111e-13 |

The K2-only error changes with apparent power `4.00335`. The apparent
post-K4 power `5.8521` is below the stated resolution floor and is not a
resolved sixth-order scaling result. The empirical floor is also not
an interval or a proved canonical-matrix error bound.

For `R_lam=[H_centered(lam)-lam^2 K2_centered]/lam^4`, the **matrix**
Richardson combination `(4 R_(lam/2)-R_lam)/3` differs from the directly
computed K4 by `3.07042e-11`. Subtracting scalar norms in place of these
matrices is invalid. Two samples alone do not control the K8 tail or
certify K6. Scalar centering is a linear map of operator norm at most
two; any rigorous input error propagation must include that factor and
the inverse powers of lambda.

### Periodic Fock-normalization warning

The physical tensor embedding of the wrapping edge is correct. Expanding
that finite ring in a single linear Jordan–Wigner order introduces a
total-parity string. Thus a global `fock_extract` quartic/higher split on
the ring contains boundary parity-string contributions. Its separately
large, cancelling component norms must not be described as large bulk
generated interactions. The complete 64-state matrix and its centered
norm remain valid. The open connected local tensor is the appropriate
object for a bulk interaction-degree decomposition.

## 6. Exact finite-M3 isolation certificate independently checked

The manager's positivity certificate was independently checked using
integer Bareiss determinants and Sylvester's criterion, rather than
reusing its LDL algorithm. The integer matrix is 100 times the realification
of the six-vertex carrier at `a=87/50`, minus `(2/5)I`. All twelve leading
principal minors are strictly positive. Their exact values equal the
products of the manager's rational LDL pivots with the correct powers
of 100; the values and source hash are in the audit JSON.

The clock trial vector `(1,1/2,1/5)` gives the exact Rayleigh quotient
`-160/129`. Hence the actual carrier parameter
`a=Delta-e_v>=449/258>87/50`, so the actual g=0 charged-cell gap exceeds
`2/5`. The conversion operator has norm at most `g=1/10`, giving
charged-cell gap at least `3/10`. Deleting the clock's first coordinate
and interlacing gives clock gap at least

```text
-1/2-(-160/129)=191/258>3/5.
```

In the even sector, an auxiliary charged excitation requires two charged
cells. Thus `H0>= (3/5)Q`. With (M1) and `||F||<=6chi`, set

```text
t=sqrt(2)|lambda|+6chi lambda^2.
```

The finite 64-state band is separated by at least `3/5-2t`, equal to
`.3171572872` at lambda=.1 and `.4585786437` at lambda=.05. The condition
`t<3/10` also provides a fixed separating resolvent contour for the
finite analytic perturbation. The associated code-angle bound
`sin(theta)<=t/(3/5-t)<1` makes its positive-overlap frame well defined.
For real lambda, positivity of F and a direct P/Q min–max comparison
give an even stronger bound; it is not needed here.

This certifies only this finite even sector's isolated 64-state band.
It neither selects this tiling among all microscopic sectors nor supplies
a thermodynamic spectral contour. The exact M3 port norm depends on its
special three-cell geometry; the code's extensive bandwidth issue at
large cell count remains.

## 7. Reproduction and frozen artifacts

```sh
/tmp/quartet-20261125-venv/bin/python contrib/unbounded_d9_ir_20261128/auditor/m3_audit_checks.py
```

The final run used one worker and about 0.53 seconds, including reading
the saved literal matrices. It writes
[m3_audit_checks.json](m3_audit_checks.json), retaining the complete
centered 64-state K4, sixth-order n=1 witness, input hashes, integer
positivity certificate and comparison diagnostics. All source inputs
are already in the team's folders. No cluster job was submitted by
this worker, and no n=2 M3 microscopic solve was run locally.

The auditor's files are frozen after this check. The outcome is complete
connected fourth-order validation at a fixed finite-coupling diagnostic,
with exact control of the finite cluster's spectral separation. It does
not close the all-scale interacting IR, dressed-momentum or compact
unitary Virasoro CFT problem.
