# Independent n=3 seven-state leading-band certificate

2026-11-28–29 UTC. **[Exact finite leading-band statement; independently
checked by Team B auditor `/root/independent_audit`, gpt-6-astra/max.]**
The actual independent-LL/RR control family reaches six simple roots at
the supplied n=3 point. Thus the reduced dimension of its control space
is not a six-root obstruction. Neither this finite member nor the n=2
member establishes arbitrary n or a microscopic compact-CFT central charge.

## Preserved input and method

The compared Team A input is its
`candidate_checks/exact_seed7_n3.json`, preserved verbatim at
`audit/inputs/team_a_seed7_n3_20261128.json`, SHA-256
`3c550433d31aa221804134f0fc160826972e6394dfef47285e5c18f2543558cc`.
The associated source `exact_seed7_n3.py` and Team A's independent
`audit_n3_controls.py/json` were opened. Reproduction uses the preserved
input, not a mutable peer file.

Let `H=2I−Adj(path_4)` and `K=H⊗I+I⊗H`. With y=x−4 the polynomial

    p(x)=y(y²−1)(y²−5)(y⁴−12y²+16)

annihilates K: its factors follow from sums of the path-four eigenvalues
`±(1+sqrt(5))/2, ±(sqrt(5)−1)/2`. The script independently verifies
`p(K)=0`, constructs K⁻¹ from this polynomial's nonzero constant term,
and verifies `KK⁻¹=I`. This differs from Team A's matrix inverse.
The endpoint source is the actual `|3,0>` and active conversions use
indices 0,1,2. All nine rational entries of the resulting T agree exactly
with the preserved input. No full-Fock finite-coupling computation is
claimed by this scalar check.

## Physical control membership

The literal alphabet remains `L0,L1,R0,R1,W,A,B`, with the antisymmetric
real pair port and the same six walk, one conversion and two LL/RR swap
transition pairs described in the n=2 audit. Here the two swap amplitudes
are independent complex numbers. The chosen logical matrix is

    M = [[−0.025212, −0.022573+0.000002i, 0],
         [−0.022573−0.000002i, −0.033668, 0.012062+0.000004i],
         [0, 0.012062−0.000004i, −0.042124]].

Every displayed decimal is an exact terminating rational specification.
In particular the diagonal is an arithmetic progression and M02=0.
These are the exact n=3 constraints of the six-real-control family.

Set `a=(5−sqrt(5))/20`. Clock probabilities are
`(a,1/2−a,1/2−a,a)`. The L1 profile is `(1−a,1/2,a)`, and the
two swap profiles are

    LL=(1/2,a),       RR=(a,1/2).

For `Mdiag=(alpha+beta,alpha,alpha−beta)` choose

    eta=beta/(1/2−a)=beta(5−sqrt(5)),
    mu=alpha−eta/2,
    kappaL=[M01/2−a M12]/[1/4−a²],
    kappaR=[M12/2−a M01]/[1/4−a²].

The denominator is positive. Substitution gives exactly the chosen M,
so no arbitrary onsite logical operator or new physical monomial has
been inserted. Background coefficients have physical scale

    W=lambda² g² |v_0 v_3|²=lambda² g²(3−sqrt(5))/40.

The carrier mass two requires the actual active energy
`Delta=2−2cos(pi/5)=(3−sqrt(5))/2>0`. All these coefficients are fixed
before taking the chain-length limit for this finite member.

## Independent root, pair-sum and velocity proof

The auditor builds every entry of

    (1+u²)h(k) = M(1+u²)+T(1+iu)²+Tᵀ(1−iu)²,
    u=tan(k/2),

as a polynomial over rational complex numbers and computes its 3 by 3
determinant. All imaginary coefficients cancel exactly. The seven real
sextic coefficients agree with the independent Team A calculation.
Six disjoint rational sign-changing brackets exhaust degree six; hence
there are exactly six real simple tangent roots. The nonzero leading
coefficient also excludes a missing k=pi root.

Independent interval refinement and rectangular complex images of
`z=(1−u²+2iu)/(1+u²)` give 21 unordered pair-product boxes. Every pair
of boxes is disjoint. The auditor's certified chord lower bound is
0.0285576892, and in particular exceeds **1/40**. The angle displays are

    −2.3177630643, −1.5774889468, −0.5147149139,
     0.5025774429,  1.4856655026,  2.4217239795.

An exact interval bound on the sextic derivative P′ supplies a velocity
bound without trusting congruence eigenvalues. At a root,

    |d(det h)/dk|=|P′(u)|/[2(1+u²)²],
    |v_branch|>=|P′(u)|/[2(1+u²)² ||h||²].

The other two eigenvalue magnitudes are each at most ||h||. A rational
row/column norm estimate gives a lower bound above **10⁻⁷** for each
leading branch speed; the less rounded bound is 1.6753471e−7. This is
in the normalized leading-symbol energy and cell momentum convention.
Physical speed in original-site units is `4W` times this number. The
simple-root proof itself already guarantees nonzero finite velocities.

Reproduce the exact calculation with

```
python3 contrib/unbounded_minimality_20261128/audit/n3_exact.py \
  --candidate contrib/unbounded_minimality_20261128/audit/inputs/team_a_seed7_n3_20261128.json \
  --output contrib/unbounded_minimality_20261128/audit/n3_candidate_audit.json
```

It takes about 0.013 seconds using only Python's standard library. The
complete rational data are in [n3_candidate_audit.json](n3_candidate_audit.json).

There is also a conservative **sufficient** robustness ball within the
Hermitian 3-orbital NN symbol class. On the twelve endpoints of the coarse
tangent brackets the smallest absolute determinant is
`mu_det=1.3774264285730475e−12`. Uniformly in k, the row bound
`B=max_i sum_j(|Re Mij|+|Im Mij|+|Tij|+|Tji|)` is
`290842483/2874960000`. For a uniform operator-norm perturbation epsilon≤B,
determinant multilinearity bounds its change by
`3B² epsilon+3B epsilon²+epsilon³≤7B² epsilon`.
Thus any perturbation strictly smaller than

    min(B/2, mu_det/(14B²)) = 9.613649885247292e−12

preserves all six sign-changing boxes. They exhaust the degree-six
polynomial, so the perturbed roots remain simple. The *coarse* pair-product
boxes themselves have chord separation at least 0.0252419103>1/40,
so all pair sums also remain distinct. This is a rigorous sufficient
radius, not a necessary coefficient precision or a measured boundary
of the band-critical region. It controls quadratic NN symbols only;
higher-range or interacting corrections need their own estimates.
[n3_robustness.json](n3_robustness.json) records the exact fractions and is
regenerated by the command above.

## Independently checked all-n leading onsite cancellation

The leading symbol must include the carrier-induced onsite term, not just
an assigned M. For this specific common-real-carrier family it cancels
to a scalar at order lambda²g², as follows. This argument was independently
derived by the manager, the auditor and researcher 2.

Gauge a cell's A-head word at position j and payload b by
`(−1)^(sum_(i<j)b_i)`; B and W words are unchanged. A's signed walk
becomes the same real walk as B's. Conversion `B R0→A R1` becomes
`|A><B| f_i†`, with f_i the payload Jordan-Wigner fermion; the reverse
is its adjoint. At the port positions `(n,0)` the antisymmetric source is

    |B A>⊗I − |A B>⊗P_L,       P_L=(−1)^N_left.

At zero conversion both source branches therefore have the same real
symmetric resolvent R and endpoint vector x. Two conversions on one
cell have a real symmetric coefficient
`K_ij=xᵀ P_i R P_j x=K_ji`. The two equal-magnitude source branches
produce, up to their common scalar factors,

    sum_ij K_ij [f_j f_i† + P_L f_j† f_i P_L]
      =sum_ij K_ij [f_j f_i†+f_j† f_i]
      =Tr(K) I.

The even bilinear commutes with P_L, and the last equality uses the CAR
and symmetry of K. The right-cell argument is identical. The cross-cell
two-conversion terms survive; the port's P_L supplies the intercell
Jordan-Wigner sign and yields the stated hopping `−2 Uᵀ R V`.

This closes the missing onsite term at the **formal leading order**
under equal real A/B carriers and equal port magnitudes. Physical
backgrounds of scale W first enter via their direct vacuum projection;
their changes to the port resolvent occur at higher joint order. The
cancellation is not asserted for unequal carriers, a complex loop,
higher powers of g, or finite-coupling many-body elimination. It is not
an infrared or ground-sector theorem.

## Limits and simplicity

This is a finite n=3 leading-band success within the six-control physical
family. It specifically refutes an attempted three-mode obstruction
based only on counting available controls. It does not extend the
n=2 arbitrary-Hermitian-readout argument to arbitrary n, nor prove that
this n=3 point lies in an open interacting CFT phase of the microscopic
model. Higher-order matching, nonzero-port sector selection, interacting
stability and conformal identification remain separate.

The small imaginary swap coefficients are substantive: the weak-sector
complex-transition magnitudes have a ratio about 2.55, whereas resolving
real and imaginary Hermitian quadratures gives a ratio about 2.90e4.
The full microscopic coefficient spread also includes the small W, g
and lambda. The six-root point has small leading velocities. A seven-state
count alone therefore does not establish a simplicity or robustness
improvement over the larger constructions.

The restricted researcher also proved a narrower failure compatible with
this success: in the **real matched-swap** n=3 subfamily, a prescribed
centered cosine-root triple `{-rho,0,rho}`, `0≤rho≤1`, is impossible.
The auditor checked its coefficient identity against a separately built
determinant on a 4 by 4 by 4 rational control grid. Because both sides
have degree at most three in each control, that unisolvent grid proves
the polynomial identity. Independent interval arithmetic checks the
remaining uniform-in-rho sign argument and its exceptional z=0 case.
Reproduce with `python3 contrib/unbounded_minimality_20261128/audit/n3_slice_audit.py`;
its source hash and output are in [n3_slice_audit.json](n3_slice_audit.json).
This excludes only that chosen symmetric root target. It is neither a
general real-matched no-go nor an obstruction to the independent complex
LL/RR candidate certified above.
