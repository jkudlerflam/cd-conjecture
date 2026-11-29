# Three-flavour seven-state candidate: exact controls, cost, and one failed slice

2026-11-28. Team B researcher 1. **[Proved physical-control membership;
small independent numerical speed checks; exact restricted algebra.]**
This note audits Team A's successful finite leading symbol. It does not
claim a microscopic CFT or an arbitrary-flavour family.

## Successful candidate and its reachable controls

Team A's [candidate](../../unbounded_smaller_d_20261128/candidate_checks/exact_seed7_n3.py)
uses its literal seven-state path-4 carrier, scalar mass two, and

\[
M=\begin{pmatrix}
-.025212&-.022573+.000002i&0\\
-.022573-.000002i&-.033668&.012062+.000004i\\
0&.012062-.000004i&-.042124
\end{pmatrix}.
\tag{1}
\]

All decimals in `(1)` are exact terminating rational numbers. The
source proves six simple roots and separation of all 21 unordered
pair sums for `M+T exp(ik)+T^T exp(-ik)`. Team B's dedicated auditor
independently reconstructs its sextic and certificates. Our work here
checks the physical controls and interpretation, not a third copy of
the root-certificate pipeline.

Let

\[
u=(5-\sqrt5)/20,\quad
\alpha=-.033668,\quad \beta=.008456,
\quad a=M_{01},\quad b=M_{12}.
\]

The clock has probabilities `(u,1/2-u,1/2-u,u)`. Its L1 profile is
`(1-u,1/2,u)`; its LL and RR swap profiles are `(1/2,u)` and
`(u,1/2)`. The exact inverse physical-control map is

\[
\begin{aligned}
\eta&=\beta(5-\sqrt5),&\quad \mu&=\alpha-\eta/2,\\
\kappa_L&=\frac{a/2-u b}{1/4-u^2},&
\kappa_R&=\frac{b/2-u a}{1/4-u^2}.
\end{aligned}
\tag{2}
\]

[TEAM_A_n3_membership.py](TEAM_A_n3_membership.py) proves `(2)` by
exact arithmetic in `Q(sqrt(5))`, and reconstructs every entry of `(1)`.
The resulting coefficients, before restoring the common weak scale, are

| Actual physical operator | Coefficient in `W` units |
| --- | ---: |
| `P_L1` | `-0.0219820954089` |
| `P_R1` | `-0.0453539045911` |
| `LL: 01 -> 10` | `-0.0560993160047 + 0.00000193681378955 i` |
| `RR: 01 -> 10` | `+0.0396294695946 + 0.00000746467783455 i` |

Each swap includes its Hermitian adjoint. Matched LL/RR coefficients
cannot realize `(1)`, because the two matched profiles coincide at
`n=3` and would require `M01=M12`. The independent-complex family
has six real background controls instead of four, with the same
physical state count and operator supports. No `WR1` readout is used.

## Literal complexity and coefficient conventions

For `K=0`, allowed by Team A's stated zero-port selection hypotheses,
the repeated bond has six head-walk transitions, two port transitions,
one conversion and two background swaps. The 11 undirected supports
are distinct; each changes both letters. Consequently none is a
one-site telescoping term. There are five generic nonzero onsite
entries: `W,A,B,L1,R1`. Fix the onsite constant by assigning zero
reference energy to `L0,R0`, and normalize the positive walk strength
to one.

In the mixed one-site/two-site complex matrix-unit basis this is
**22 directed off-diagonal units plus five onsite diagonal units,
or 27 literal monomials**. In the basis of real-symmetric and
imaginary-antisymmetric Hermitian transition operators it is nine
real transitions plus four swap quadratures plus five onsite
projectors, **18 nonzero basis components**. Giving LL and RR
independent coefficients adds two controls, not operator supports.
These counts were checked against the explicit physical transition
list; they are not a count of grouped symbols in a formula.

The weak-control ratios depend on the explicitly stated basis:

- Using complex transition magnitudes and the two physical field
  coefficients gives about `2.55205`.
- Splitting the two swaps into their real Hermitian quadratures gives
  about `28964.74`, because the imaginary parts are small.

The first number alone hides a real tuning issue. Neither number is
the full microscopic coefficient spread: the latter also includes
unit walks, head energies, `g`, `lambda`, and the common weak scale

\[
W=\alpha_{\rm clock}^4\lambda^2g^2,
\qquad \alpha_{\rm clock}^4=u^2=0.0190983005625\ldots.
\tag{3}
\]

For example the smallest displayed imaginary coefficient is
`1.9368...e-6 W`, whereas the walks have unit magnitude. Full
microscopic spread cannot be reported without choosing `g,lambda`
and the other physical energies. This candidate is a dimension
reduction with a finite band certificate, not yet a simple
moderate-ratio critical Hamiltonian.

## Physical velocities are not whitening eigenvalues

At a simple zero of a three-by-three Hermitian symbol, let

\[
e_2=\tfrac12[(\operatorname{tr}h)^2-\operatorname{tr}(h^2)].
\]

The other two eigenvalues have product `e2`, so the zero branch's
speed is exactly

\[
\epsilon'(k)=\frac{\partial_k\det h(k)}{e_2(k)}.
\tag{4}
\]

We evaluated `(4)` directly at the source's six root diagnostics,
using the determinant's row derivatives and no eigenvector fit or
congruence transformation. The smallest absolute normalized slope
is `1.21266515674e-6`; the largest/smallest ratio is about `4.938`.
The source separately provides a conservative exact positive lower
bound `1.67534712767e-7`. The numerical slope and that certified
lower bound should not be conflated.

All six zeros occur in the **same highest eigenband**; the other
two eigenvalues are negative at each zero. Thus the count corresponds
to three Fermi pockets, not one mode for each distinct matrix band.
The slopes have three positive and three negative signs, giving the
leading free value `c=3` if that symbol is regarded as its own free
chain. This does not identify the interacting physical infrared CFT.

With microscopic lattice spacing one, a cell has length four.
The physical momentum is `k_phys=k_cell/4`, hence

\[
v_{\rm physical}=4W\epsilon'(k_{\rm cell}).
\tag{5}
\]

The smallest leading physical speed is therefore approximately
`9.26393745803e-8 lambda^2 g^2`. This is an emergent low-energy
suppression, additional to the microscopic coefficient hierarchy.

The source certifies a sufficient independent six-control box of
absolute halfwidth `1e-13` in normalized control units. This proves
an open leading-band region. It is a conservative sufficient box,
not a measured necessary precision or a finite-coupling microscopic
stability radius. Its positive pair margin does not control higher
interactions by itself.

## Exact failed slice of the smaller matched-control family

For future work, one natural real matched-swap construction can be
excluded exactly. This is deliberately narrower than the successful
independent-complex family above.

Use the same exact path-4 `T`, but restrict

\[
M=\begin{pmatrix}\mu+z&t&0\\t&\mu&t\\0&t&\mu-z\end{pmatrix},
\qquad \mu,z,t\in\mathbb R.
\tag{6}
\]

**[Proved; independently checked] Restricted lemma.** Its determinant cannot have the three cosine
roots `{-rho,0,rho}` for any `0<=rho<=1`. This does not exclude
asymmetric triples in the real matched family or complex matched
swaps, and it has no implication against `(1)`.

Here is a complete reduction to small exact rational inequalities.
Let `x=cos k`, `u_i=2T_ii`, `s_ij=T_ij+T_ji`,
`a_ij=T_ij-T_ji`, `b_ij=4T_ij T_ji`, and

\[
K=-a_{01}a_{12}s_{02}+a_{02}(s_{01}a_{12}+a_{01}s_{12}).
\]

The determinant is `d0+d1 x+d2 x^2+d3 x^3`, with

\[
\begin{aligned}
d_3&=8\det T>0,\\
d_2&=A_\mu\mu+A_z z+A_t t,\\
A_\mu&=u_0u_1+u_0u_2+u_1u_2-b_{01}-b_{12}-b_{02},\\
A_z&=u_1(u_2-u_0)+b_{01}-b_{12},\\
A_t&=-2(s_{12}u_0+s_{01}u_2)+2s_{02}(s_{01}+s_{12})
       -2a_{02}(a_{01}+a_{12}).
\end{aligned}
\tag{7}
\]

Symmetric centered roots require `d2=0`, giving
`t=A mu+B z`, where `A=-A_mu/A_t`, `B=-A_z/A_t`.
Numerically `A≈.4072164843`, `B≈.1531156496`.
If `z!=0`, set `r=mu/z`. Exact expansion gives

\[
d_1=z^2Q(r)+C_1,\qquad d_0=z[z^2C(r)+L(r)],
\tag{8}
\]

where all the following coefficients are rational:

\[
\begin{aligned}
C_1&=-u_0a_{12}^2-u_1a_{02}^2-u_2a_{01}^2+2K>0,\\
Q(r)&=(u_0+u_1+u_2)r^2+(u_2-u_0)r-u_1\\
&\quad +(2s_{02}-u_0-u_2)(Ar+B)^2
 -2(Ar+B)[(s_{12}+s_{01})r+s_{12}-s_{01}],\\
C(r)&=r^3-r-2r(Ar+B)^2,\\
L(r)&=-r(a_{12}^2+a_{02}^2+a_{01}^2)-a_{12}^2+a_{01}^2
       +2(Ar+B)a_{02}(a_{01}+a_{12}).
\end{aligned}
\tag{9}
\]

Write `s=rho^2` in `[0,1]`. The remaining target coefficients,
`d1=-s d3` and `d0=0`, require

\[
E_s(r)=(-s d_3-C_1)C(r)+L(r)Q(r)=0,
\qquad z^2=\frac{-s d_3-C_1}{Q(r)}.
\tag{10}
\]

[TEAM_A_n3_slice.py](TEAM_A_n3_slice.py) supplies the exact rational
coefficients and checks:

1. The cubic `E_s` has positive leading coefficient and strict
   endpoint sign changes in each of the disjoint rational intervals
   `[-1.017,-1.015]`, `[.010,.011]`, `[1.211,1.213]`, uniformly for
   `s` in `[0,1]`. Checking `s=0,1` suffices because every endpoint
   value and the leading coefficient are affine in `s`.
2. These three roots exhaust its cubic degree. Exact interval
   evaluation makes `Q` strictly positive on all three intervals;
   its smallest interval lower bound exceeds `0.00028339`.
3. Therefore `(10)` forces `z^2<0`, impossible for real controls.
   At `z=0,mu!=0`, the separate constant-term equation instead
   forces `rho^2=513.5778877...>1`; at the origin `d1=C1>0`.

This proves the restricted lemma for the entire closed `rho`
interval. It is not an extrapolation of a failed root scan. The
script separately verifies the determinant coefficient formulas at
21 rational control/half-angle points using direct exact complex
three-by-three determinants. Its complete exact output is
[TEAM_A_n3_slice.json](TEAM_A_n3_slice.json).

The dedicated auditor's [separate check](../audit/n3_slice_audit.py)
uses a `4^3` unisolvent control grid for the degree-at-most-three
coefficient identities and a separate `4^2` grid for the homogeneous
reduction, then independently recomputes the rational interval proof.
Its [record](../audit/n3_slice_audit.json) passed without importing the
derivation routines above. No human review is implied.

## Reproduction and remaining scope

```sh
python3 contrib/unbounded_minimality_20261128/restricted/TEAM_A_n3_membership.py
python3 contrib/unbounded_minimality_20261128/restricted/TEAM_A_n3_slice.py
```

Both use only the standard library and take milliseconds. Team A's
literal many-body carrier test and Team B's independent root audit
are separately recorded; this note does not replace them.

The successful finite `n=3` example defeats an obstruction based
only on tridiagonality and arithmetic diagonal entries. The
six-control profiles remain strongly restricted for arbitrary `n`.
Whether they admit all-n simple nonresonant bands, and whether those
bands match a selected compact unitary microscopic CFT, remains
open. No larger cell search or cluster job was launched by this worker.
