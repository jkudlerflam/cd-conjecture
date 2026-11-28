# A chiral seven-state finite seed with exact legal-sector invariance

2026-11-28. Researcher `/root/compression_rules`, model `gpt-6-astra`,
reasoning `max`. Independent agent audit by `/root/independent_audit`,
same model/settings; no independent human review is claimed.

**[Proved finite algebra; independently checked.]** A literal Hermitian,
one-site translation-invariant nearest-neighbour bond on **seven physical
states** has an exactly invariant frozen legal sector whose leading
two-flavour quadratic Hamiltonian has four simple Fermi roots and all ten
unordered pair sums distinct. A rational certificate gives a pair-sum
chord gap above `0.2648307629302608`. An independent box of absolute
halfwidth `10^-6` in four normalized background controls retains four
simple roots and all pair sums distinct. This is a new finite seed, not
the previously tested seven-state deletion with only a uniform field.

**This does not establish arbitrary central charge or a microscopic
CFT theorem.** The conditional weak-coupling infrared prediction is total
unitary compact Virasoro `c=2` in the selected sector, assuming the missing
many-cell matching, sector selection, and infrared steps. In particular,
`c=2` is below `d-1=6`. The primary result is a smaller alphabet with a
nonresonant finite multichannel mechanism. The arbitrary-n step is open.

The reciprocal version of this new seed is **unstable** in the audited
leading two-channel flow. Its `D-Y=-0.6636251872 g²`; the chiral physical
swap is essential. The positive RG sign of the distinct nine-state
resonant seed must not be transferred to this bond.

## Literal alphabet, basis, and all rules

The ordered on-site basis is

```
L0, L1, R0, R1, W, A, B.
```

There are four oriented data states and three heads. There is no marker,
vacancy, hidden express state, or blocked interpretation of d. Let
`E(out;in)=|out><in|` be a two-site matrix unit. The complete
off-diagonal bond is the following table **plus its Hermitian conjugate**:

| Input | Output | Coefficient |
|---|---|---:|
| `W R_a` | `L_a W` | `-1`, a=0,1 |
| `A R_a` | `L_a A` | `-(-1)^a`, a=0,1 |
| `B R_a` | `L_a B` | `-1`, a=0,1 |
| `W W` | `B A` | `+lambda` |
| `W W` | `A B` | `-lambda` |
| `A R1` | `B R0` | `g` |
| `L0 L1` | `L1 L0` | `tau kappa` |
| `R0 R1` | `R1 R0` | `tau kappa` |

Here `g,lambda` are real and positive, `kappa` may be complex, and
`tau=lambda² alpha⁴ g²`. For the n=2 point `alpha=1/2`, hence
`tau=lambda²g²/16`. With

```
P_H=P_W+P_A+P_B,  P_exc=P_A+P_B,
N=P_L1+P_R1,     N_L=P_L1,
o=nu P_H + Delta P_exc + tau(mu N+eta N_L),
Pi_bad=sum_(a,b=0,1) |L_a R_b><L_a R_b|,
h=h_offdiag + (o tensor I+I tensor o)/2 + K Pi_bad,
```

the bond is completely specified on all 49 two-site basis states.
`bond7_chiral.py` implements this literal table, including the sign of
the imaginary swap. The coefficients are fixed before any L→infinity
limit. No convenient logical operator is supplied independently of the
physical terms above.

The exact additive charge is

```
q(L_a)=q(R_a)=2a, q(W)=0, q(A)=-1, q(B)=+1.
```

Every rule preserves it. Number-changing logical locks are therefore
excluded by an actual microscopic U(1), rather than assumed away.

## Exact invariance and the code projection

Let `F` count adjacent `L_a R_b` pairs on the physical ring. Every listed
transition preserves F on every word, not merely on legal words. For a
walk `H R_a↔L_a H`, neither external neighbour can create or destroy an
LR pair: its changed left letter is H or L and its changed right letter
is R or H. Conversions preserve L/R/head categories; ports change only
head species; data swaps preserve the category at each site. Diagonal
terms commute with F. Thus the F=0 sector is exactly invariant at finite
K. The 1078 four-site context checks in `bond7_chiral.py` exhaust every
directed transition and its two neighbours, with no violation. Total
head number is also exactly conserved.

A length n+1 legal cell has words

```
L_(a0)...L_(a(j-1)) H R_(aj)...R_(a(n-1)),
j=0,...,n, H in {W,A,B}.
```

At g=lambda=tau=0 the neutral clock is the path of n+1 vertices,

```
v_j=sqrt[2/(n+2)] sin[pi(j+1)/(n+2)],
E_v=-2 cos[pi/(n+2)],
G|a>=sum_j v_j |j;a>, alpha=v_0=v_n.
```

Set `Delta=2+E_v` at the intended n. The charged scalar path above the
vacuum then has matrix `H=2I-adjacency(path_(n+1))`. This Delta remains
fixed when comparing other cell lengths. It is not retuned competitor
by competitor.

The background projections hold on the **entire** 2^n-dimensional Fock
code, not only its one-particle sector:

```
G† N G = sum_i f_i†f_i,
G† N_L G = sum_i p_i f_i†f_i, p_i=sum_(j>i) v_j²,
(B_L)_(i,i+1)=sum_(j>=i+2) v_j²,
(B_R)_(i,i+1)=sum_(j<=i) v_j².
```

The matched swap has upper off-diagonal `kappa(B_L+B_R)`. Its conjugate
is the lower off-diagonal. For n=2, `p=(3/4,1/4)` and
`(B_L+B_R)_01=1/2`. Therefore the three real controls mu,eta,Re kappa
span every real symmetric 2 by 2 M, and Im kappa supplies its imaginary
off-diagonal. These terms preserve exact legal invariance. The earlier
shared-R0 resonant seed did not have that property for all its weak swaps.

## Exact two-flavour symbol and a physical chiral perturbation

Gauge the A carrier by the parity of the crossed bits. With

```
R=(H tensor I+I tensor H)^(-1), x=R|n,0>,
U_i=(|i><i| tensor I)x, V_i=(I tensor |i><i|)x,
T_ij=-2 U_i^T R V_j, i,j=0,...,n-1,
```

the order lambda²g² pair Hamiltonian is Gaussian on the full pair Fock
space. Its combined on-cell term cancels before the explicit background
controls are added. At n=2,

```
T = [ -4071/1404928, -1367/702464
      -12343/702464, -9/1024 ].
```

Let `S=(T+T^T)/2`, `A=(T-T^T)/2`, `a=A_01=1/128`. Exactly,

```
det S=-4302981/61681958912,
det T=-538213/61681958912,
rho²=a²/(-det S)=3764768/4302981.
```

Set `c0=1/5`, `r=2/3`,

```
x0=(1-rho²)c0,
epsilon²=4[rho²+(1-rho²)(r²-rho² c0²)],
|S|=[(tr S)S-2(det S)I]/sqrt[(tr S)²-4det S],
M0=epsilon |S|-2x0 S.
```

Define the physical controls by these algebraic expressions:

```
eta=2(M0_00-M0_11), mu=M0_00-3eta/4,
kappa=2 M0_01 + 2i delta, delta=1/10000.
```

Their decimal values are diagnostic, not the definition:

```
mu=.026706778130655348,
eta=-.013589980389741456,
kappa=.02251040608231911 + .0002 i.
```

The physical leading Bloch matrix is
`h(k)=M0+i delta [[0,1],[-1,0]]+T exp(ik)+T^T exp(-ik)`.
With `C=-4det T>0`, its exact determinant is

```
det h(k)=C[r²-(cos k-c0)²]-4a delta sin k-delta².       (1)
```

At delta=0, the four roots have cosine -7/15 and 13/15. The derivative
of the difference between their two opposite-momentum pair sums is
`8a/(Cr)=1445670912/538213`, which is nonzero. This identifies the
physical asymmetry that evades reciprocity. It is not a reflection
argument based only on complex notation.

For the stated finite delta, put `t=tan(k/2)` in (1). Multiplying by
`(1+t²)²` gives a rational quartic. Four disjoint sign-changing rational
intervals give exactly four simple real roots. Rational midpoint images
`z(t)=(1-t²+2it)/(1+t²)` and the bound `|dz/dt|<=2` enclose their unit
circle locations. Every pair of distinct unordered pair products has
disjoint discs. `exact_seed7.py` executes this proof in the standard
library; the certificate is in `exact_seed7.json`.

The resulting roots are approximately

```
-2.119397853253471, -.46083331817366946,
 .5959486784447471, 1.9842824929823937.
```

The independent audit gives physical slopes, in units tau,
`(.0008575381351,-.0012914955853,.0010744682141,-.0007561289443)`.
They are computed in the orthonormal code, not inferred from congruence.
No common spacetime velocity is claimed.

With T held fixed, an independent box of absolute halfwidth `10^-6` in
`(mu,eta,Re kappa,Im kappa)` is also certified. A uniform bound
`||h(k)||<.08` and `||Delta M||<3*10^-6` bounds the determinant change
by `4.80009e-7`. The smallest unperturbed endpoint determinant in four
widened rational brackets is above `6.82387e-7`; the pair-sum chord
margin stays above `.13471588` throughout the box. This is a finite
leading-band robustness result, not a microscopic finite-g error budget.

## Independent full-Fock audit and the resonant control

The independent auditor built the literal charged pair space of dimension
576 and its full 16-dimensional payload Fock source. It matched the
rational T to `7e-18`, found Gaussian order-g² residual `2.1e-17`, and
reconstructed order-g⁴ from quadratic and quartic terms with residual
`1.7e-17`. The complex background projection was checked on the full
Fock space. The auditor independently certified the rational chiral
quartic and a pair-sum chord gap above 1/4. See
[`../independent_audit/README.md`](../independent_audit/README.md).

At delta=0 the actual generated pair-transfer interaction instead has
`D=.1742359788 g²`, `Y=.8378611660 g²` in the stated leading two-channel
flow. That reciprocal point lies outside its irrelevant basin. This is
a failed route with a precise scope; it neither invalidates the distinct
d9 resonant seed nor proves instability of every reciprocal design.

For delta=1e-4 the leading roots have no quartic pair-sum resonance and
there is an exact microscopic U(1). This removes the tested marginal
pair-transfer lock at that leading point. Showing that the dressed roots
retain their margins, and controlling all many-cell interactions, remain
separate tasks before inferring a microscopic c=2 theory.

## What is available at n=3 and at arbitrary n

The same alphabet and code exist for each finite n. An actual structured
extension uses independent complex LL and RR swap coefficients and one
additional diagonal two-site operator `zeta |W R1><W R1|`, whose
projection is `zeta diag(v_i²)`. It therefore supplies

```
M_n=mu I+eta diag(p_i)+zeta diag(v_i²)
    + upperdiag(kappa_L B_L+kappa_R B_R) + h.c.
```

Only the displayed nearest-neighbour off-diagonals receive the h.c.;
the three diagonal terms are counted once. The new readout is simpler
than a cross-cell boundary projector and keeps F and charge conserved.

For n=3, with `a0=(5-sqrt(5))/20`, `b0=(5+sqrt(5))/20`,

```
v²=(a0,b0,b0,a0), p=(1-a0,1/2,a0),
B_L=(1/2,a0), B_R=(a0,1/2), readout=(a0,b0,b0).
```

The two off-diagonal profile vectors have determinant `1/4-a0²>0`.
The three diagonal vectors are independent. These **seven real physical
controls** span every Hermitian tridiagonal 3 by 3 M, while the `(0,2)`
complex entry is unavailable. Researcher `/root/candidate_checks`
independently projected all seven controls on the full n=3 code, with
residual below `4.5e-16` and no leakage; its n=3 continuation is recorded
in [`../candidate_checks/`](../candidate_checks/).

This is an **enlarged control family**. Independent kappa_L and kappa_R
add two real controls on existing matrix-unit supports; zeta adds both
a control and a diagonal monomial. A six-root n=3 result for that family
would not establish n=3 for the primary bond with only mu,eta and one
matched complex kappa. The same-control extension is a separate test.

At general n this remains a seven-real-parameter structured onsite
family, not an arbitrary n by n matrix. An arbitrary-c route would need
2n simple roots and interaction/sector control for this actual profile
family, or new literal rules that produce a provable alternative. The
two-dimensional absolute-value identity does not provide that theorem.
The carrier gap `2-2cos[pi/(n+2)]` also decreases with n, so no uniform
perturbative radius follows from the finite n=2 seed.

## Simplicity, dimensions, and coefficient accounting

The primary bond has 11 Hermitian transition supports, or **22 directed
off-diagonal matrix units** in the displayed basis; the complex swaps
each use two Hermitian quadratures. There are four forbidden-pair
projectors and five generically nonzero on-site projectors (L1,R1,W,A,B).
Grouping equal terms does not reduce these literal counts. The enlarged
n=3 controls add one diagonal two-site projector and unmatch existing
swap coefficients, without adding states or off-diagonal support.

Allowing the primary matched family to vary gives ten independent real
controls including the common walk scale: walk,nu,Delta,K,g,lambda and
four background controls. Fixing the positive common walk scale leaves
nine. The displayed seed ties some of them to explicit formulas. The
onsite energy convention removes the irrelevant common constant; the
symmetric bond split adds no telescoping term.

After removing tau, the literal weak on-site coefficients are
`mu+eta=.013116797740913892` and `mu=.026706778130655348`;
the two complex swap coefficients have modulus about `.02251129`.
Their modulus ratio is about 2.04. In a real Hermitian-quadrature basis
the imaginary swap coefficient `.0002` is an additional smaller scale;
the weak-block coefficient spread is about 133.54 and the phase is about
.00888 radians. These are different, explicitly stated basis conventions.

The full microscopic hierarchy remains severe: walk=1, conversion g,
port lambda, and controls of order `tau=lambda²g²/16`, plus the sector
penalty K. No fully budgeted finite `(g,lambda,K)` tuple or modest full
coefficient ratio is claimed. Small physical d and small weak-block
modulus spread do not erase this hierarchy. The exact dimensionless
weak-bond norm is `mu/2+|kappa|` at the primary point, approximately
`.03586468`; a conservative triangle bound is below `.04922`.

## Other state-sharing routes checked

Two direct mergers do not preserve the useful protections automatically:

* **W=R0:** the literal walk `R0 R_a↔L_a R0` acts inside right-data
  stretches and can nucleate an extra apparent head. Without additional
  context or rules, it does not preserve the markerless one-head grammar.
  This is a local failure of that merger, not a lower bound on d.
* **XA=XB=X with both rail switches retained:** each same-neighbour switch
  forces `q_X=q_A=q_B`; conversion then forces `q_R1=q_R0`, and ports
  force `q_W=q_X`. There is no remaining nontrivial additive payload U(1).
  New number-changing locks must be audited before invoking a liquid
  argument. Loss of this symmetry alone is not an instability theorem.

The successful finite seed above instead deletes the express states
while adding physically implementable, asymmetric background controls.
It does not claim an optimal alphabet or exclude another d<=6 mechanism.

## Reproduction and status of the remaining work

From the repository root, Python standard library only:

```
python3 contrib/unbounded_smaller_d_20261128/compression_rules/exact_seed7.py
python3 contrib/unbounded_smaller_d_20261128/compression_rules/bond7_chiral.py
```

Both checks finish in well under one second; the exact arithmetic portion
is about 5 milliseconds here. NumPy is needed only to materialize the
49 by 49 bond with `full_bond`. No cluster job was submitted by this
researcher. Manager-owned jobs and Git publication are recorded one
directory above. No Git mutations were performed by this worker.

The actual missing ingredients are: a nonzero-port thermodynamic
ground-sector comparison; a local, many-cell matching estimate that
includes the weak background terms and higher-port processes; dressed
momentum/velocity margins; a controlled infrared conclusion; and an
arbitrary-n construction within the actual physical control space.
The manager's selection analysis is a separate contribution and must
be read with its own hypotheses.

Sources read: the complete campaign specification, `bond9.py`, the
seven-letter negative model and its scope, the distinct nine-state
resonant audit (including BOND/SYMBOL/INTERACTIONS/LIMITS), and the
three-flavour failure summary in ROUND5_RESULTS_20261118.md. The exact
two-dimensional determinant technique is adapted from that resonant
audit, with the different path length, physical grammar, hopping,
generated interaction sign, and chiral controls derived here.
