# Relative endpoint control for the actual L1 readout

2026-11-28. **[Proved below; independently derived and agent-checked by
`/root/auditor`, GPT-6 Astra / Max; no independent human review.]**

This lemma concerns the modified nine-state W clock and its physical L1
field. It does not use the conserved-Q field of the original mobile model.
It introduces no new physical state or Hamiltonian term. Its application
below improves a local fourth-order matching bound; it is not an exact
infrared elimination.

## 1. Clock and statement

For n>=1 and 0<q<=1/4, on clock sites j=0,...,n let

    H(h) = -q adjacency(path_(n+1)) - |0><0| + sum_i h_i D_i,
    D_i(j,j)=1_(j>i),     h_i>=0,     i=0,...,n-1.

Write its unique positive normalized ground vector as v(h), its eigenvalue
as e(h), and zeta(h)=[v_0(h)v_n(h)]^2. Define

    B_i(q,n) = (n-i)/(1-q^2) + q^2/(1-q^2)^2,
    B_sum(q,n) = n(n+1)/[2(1-q^2)] + n q^2/(1-q^2)^2.

Then, uniformly at every finite nonnegative h,

    0 <= partial_(h_i) log v_0 <= B_i,
    -B_i <= partial_(h_i) log v_n <= 0,
    0 < -partial_(h_i) log zeta <= 2 B_i.                (1)

In particular,

    exp[-2 sum_i h_i B_i] <= zeta(h)/zeta(0) <= 1.       (2)

There is no factor inverse in v_n or zeta on the right. All constants are
polynomial in n at fixed q<=1/4. The estimates allow different bit words
and hence different field profiles on adjacent cells.

## 2. Ground-vector ratios

Set s=-e(h) and U_j=sum_(i<j) h_i, so U_0=0 and U_j is nondecreasing.
The prior zero-field factorization gives e(0)>-1-q^2. Min-max and a
two-component trial vector with a small positive component at j=1 give

    -1-q^2 < e(0) <= e(h) < -1,
    1 < s < 1+q^2.

For r_j=v_(j+1)/v_j and r_n=0, the eigenvalue equation reads

    r_j = q/[s+U_(j+1)-q r_(j+1)],
    r_0=(s-1)/q.                                      (3)

Every denominator in (3) is positive by positivity of v. Backwards
induction, using U_(j+1)<=U_(j+2), proves

    0=r_n < r_(n-1) < ... < r_0 < q.                  (4)

Indeed r_(j+1)>=r_(j+2) makes the denominator for r_j no larger than the
denominator for r_(j+1). The base step is r_(n-1)>r_n. Thus, with
pi_j=v_j^2, P_j=sum_(s<=j) pi_s and S_j=1-P_j,

    pi_0 >= 1-q^2 > 1/2,
    S_j <= v_(j+1)^2/(1-q^2).                         (5)

The last inequality is a geometric tail bound. It remains valid after
the actual bit-dependent readout has distorted the clock.

## 3. Current identity and endpoint derivatives

Let R=(H(h)-e(h))^+ and

    f_i(j) = (R D_i v)_j/v_j,
    gamma_i=<v,D_i v>,     c_j=q v_j v_(j+1)>0.

Normalized eigenvector perturbation gives
`partial_(h_i) log v_j=-f_i(j)` and `sum_j pi_j f_i(j)=0`.
The ground-state transform has divergence-form conductances c_j. Summing
the centered source through edge j gives

    J_i(j) = sum_(s<=j) pi_s [1_(s>i)-gamma_i]
           = -P_min(i,j) S_max(i,j).

Consequently

    d_i(j):=f_i(j+1)-f_i(j)
          = P_min(i,j) S_max(i,j)/c_j > 0.             (6)

For j>=i, use S_j<=v_(j+1)^2/(1-q^2) and r_j<=q. For j<i, first use
`S_i<=q^(2(i-j)) v_(j+1)^2/(1-q^2)`. Both cases give

    0<d_i(j)<=q^(2 max(i-j,0))/(1-q^2),
    sum_(j=0)^(n-1) d_i(j) <= B_i.                   (7)

Centering f fixes its two endpoints exactly:

    f_i(0) = -sum_j S_j d_i(j) <= 0,
    f_i(n) =  sum_j P_j d_i(j) >= 0.                 (8)

Moreover `f_i(0)+f_i(n)=sum_j(2P_j-1)d_i(j)>0` by (5).
Equations (7)-(8) prove (1); integrating along any monotone path from
zero to h proves (2). Nothing here divides a generic vector norm bound by
an exponentially small endpoint.

## 4. Unlike neighbouring words and the port source

The source amplitude on a left/right pair of words is proportional to

    a(h_left,h_right)=v_n(h_left) v_0(h_right),        (9)

not to the same-word expression `sqrt(zeta(h))`. Integrating the separate
endpoint estimates (1) gives

    exp[-sum_i h_left,i B_i]
       <= a(h_left,h_right)/a(0,0)
       <= exp[sum_i h_right,i B_i].                 (10)

For the physical readout, h_left,i=h_L b_left,i and likewise on the right.
Every ratio is then in `[exp(-h_L B_sum),exp(h_L B_sum)]`.
Identify the abstract bit code with its field-distorted W-clock ground
states. A port maps distinct bit words into orthogonal charged sources;
its two head species have the fixed phases of the literal bond. Thus,
writing beta=sqrt(2 zeta(0)),

    ||source(h_L)|| <= beta exp(h_L B_sum),
    ||source(h_L)-source(0)|| <= beta [exp(h_L B_sum)-1].   (11)

These statements control the endpoint source itself. They do not claim
that all charged propagator denominators or all effective interactions
are accounted for by an endpoint multiplier.

## 5. Improved complete mixed fourth-order coefficient

Use the prior expansion convention

    H(lambda)=H_0(g)+lambda V+lambda^2 F,
    F=chi (N_(L1),left+N_(L1),right),
    beta=sqrt(2 zeta),   ||R V P||<=beta/G,

on one edge, with finite g included in H_0, `G>=3` under the original
modified-model hypotheses. The weighted fourth-order mixed coefficient is

    K4mixed = P V R F R V P + P F R V R V P + P V R V R F P
               -{A,F0}/2,
    A=P V R^2 V P,       F0=P F P.                   (12)

All four terms, including source dressing and normalization, are retained.
The vector R F P lives entirely in the product W-clock sector; no g
conversion acts there. For each bit word, V R F P is its original port
source times

    chi [sum_i b_left,i f_i(n)+sum_i b_right,i f_i(0)].

The first sum is in `[0,B_sum]`, the second in `[-B_sum,0]`. The source
outputs for distinct words are orthogonal, hence the exact operator bound

    ||V R F P|| <= beta |chi| B_sum.                 (13)

The two cross terms in (12) are adjoints and each factors through
`V R F P` and `R V P`; together their norm is at most
`2 beta^2 |chi| B_sum/G`. The first and normalization terms are bounded
using `||F||,||F0||<=2n|chi|` and `||A||<=beta^2/G^2`.
Therefore

    ||K4mixed|| <= B_mix,new,
    B_mix,new = 8n |chi| zeta/G^2
                    +4 |chi| zeta B_sum/G.           (14)

This replaces the old

    8n |chi| zeta/G^2 +8n |chi| sqrt(zeta)/(delta G).

The improvement is the source term's factor zeta instead of sqrt(zeta),
with an explicit polynomial endpoint constant. The clock gap delta need
not appear in that part because its inverse was solved using currents.
One may substitute (14) into the existing connected C4 bound; the port-only,
field-square and higher-order remainder terms remain necessary.

With the actual band readout `chi=g^2 s0 epsilon/q^2` and
`W=lambda^2 g^2 s0`, its physical contribution divided by W obeys

    lambda^4 B_mix,new/W
       <= lambda^2 epsilon zeta/q^2 [8n/G^2+4B_sum/G].   (15)

This removes the previous source term's weaker square-root visibility
suppression. It does not remove the other coefficient hierarchies or the
large constants from conversion to an all-vertex interaction norm.

At n=2,q=.21, `B_sum=3.2349294548`, so for G=3 the new mixed bound is
about `0.00990309 |chi|`, while the old estimate was about
`0.432990 |chi|`. This is an approximately 43.7-fold improvement at the
shared diagnostic, and a much larger relative improvement as zeta shrinks.
The numerical constants are illustrative; (14) is the all-n statement.

At the actual n=2,D=8 diagnostic with g=.13, a full literal two-cell check
with chi factored out gives `||V R F P||=0.1628417881`, below the new
bound `0.1844676261`. The complete mixed matrix has norm
`0.0011877146684`, below (14)'s `0.0099030850516`. This calculation uses
the full sixteen-dimensional code and all 2,448 literal even-charge
states; it does not estimate the mixed term from its one-particle block.
The output is [checks.json](checks.json), field
`finite_g_readout_mixed_bound_check`.

## 6. Scope and independent check

The sign and endpoint proof were independently derived by `/root/auditor`,
which also checked the unlike-word source and factorization in (13).
The audit's separate small-clock and CAR calculations are recorded in
[the audit folder](../auditor/). Neither agent's check is human review.

This result does not establish a complete infrared matching theorem.
It controls exactly the physical L1 source distortion and a finite-order
local coefficient, at fixed n and fixed coefficients independently of the
number of cells. The global code band can still overlap auxiliary states;
all-scale low-energy integration and dressed-momentum control remain open.
