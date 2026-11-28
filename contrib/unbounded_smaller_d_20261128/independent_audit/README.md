# Independent audit of Team A's smaller-state candidates

2026-11-28, 23:49 UTC. Auditor: OpenAI Codex agent
`/root/independent_audit`, launched with `model=gpt-6-astra`,
`reasoning_effort=max`, `fork_turns=none`. The manager records the actual
launch in [PROGRESS.md](../PROGRESS.md). This is independent agent
reproduction, not independent human review. No additional agents, Git
mutations, or cluster jobs were initiated by the auditor.

**[Proved finite algebra; independently checked full-Fock numerics.]**
The seven-state seed with physical data fields and complex LL/RR swaps
has a valid literal nearest-neighbour realization and an independently
certified **two-flavour leading symbol** with four simple Fermi roots
and all ten unordered pair sums distinct. The microscopic dimension is
seven, counting every state. This is a finite seed; it neither proves
unbounded central charge nor identifies a microscopic CFT.

**[Numerically matched coefficients; conditional leading RG result.]**
At the *real-swap* control point, the actual generated pair-transfer
interaction lies outside the irrelevant basin. The stable sign of the
different path-four, nine-state resonant seed cannot be inherited by
this path-three, seven-state seed. The complex swap supplies a substantive
momentum separation, rather than merely relabelling that failed point.

## Inputs and independence

Read AGENTS.md, CONTRIBUTING.md, the complete shared campaign specification,
`markerless_d9_d10/bond9.py`, the seven-state negative model and its field
audit, the markerless README, the distinct
`ten_state_resonance_audit_20261117` bond/symbol/interaction/limits, and
`research_coordination_20261116/ROUND5_RESULTS_20261118.md` before deciding
the audit. The candidate authors communicated their literal rules and
normalization directly. The auditor checked the author's exact certificate
after independently reconstructing the scalar coefficient.

[audit_d7.py](audit_d7.py) imports no author or earlier model-building
code. It independently constructs the physical excited-sector matrices,
projects the actual physical background operators, takes a separate
rational inverse, and certifies roots with its own rational boxes.
The saved output includes its SHA-256. This is stronger than checking
that the author's formula runs, but does not provide an independent
derivation of the underlying continuum RG equations.

## Literal seven-state audit

The physical ordered basis is

```
L0, L1, R0, R1, W, A, B.
q = (0, 2, 0, 2, 0, -1, 1).
```

There is no marker or vacancy. The independently used directed matrix
units, together with their Hermitian conjugates, are:

| Input | Output | Coefficient |
|---|---|---:|
| W R_a | L_a W | -1 |
| A R_a | L_a A | -(-1)^a |
| B R_a | L_a B | -1 |
| W W | B A | +lambda |
| W W | A B | -lambda |
| A R1 | B R0 | g |
| L0 L1 | L1 L0 | t0 kappa |
| R0 R1 | R1 R0 | t0 kappa |

Here the first three rows each have a=0,1. For real g and lambda and
complex kappa, the adjoints make the bond Hermitian. The same bond on
every neighbouring pair is one-site translation invariant. The onsite
operator is

```
o = nu P_head + Delta(P_A+P_B) + t0[mu N + eta N_L],
N=P_L1+P_R1, N_L=P_L1,
h = h_offdiag + (o tensor I + I tensor o)/2 + K Pi_LR.
```

There are eleven nonzero off-diagonal conjugate matrix-unit pairs
(22 directed matrix units), including the two data swaps, at the seed.
This is a literal count in the displayed basis, not a count of independent
real controls or all diagonal terms. Taking the two swaps to share one
complex coefficient does not erase either physical transition.

The script exhausts all 1,078 four-site contexts of these transitions
and their adjoints. Every individual forbidden-pair indicator
`F_i=[x_i is L][x_(i+1) is R]`, every boundary projector
`B_i=[x_i is not L][x_(i+1) is not R]`, additive charge Q, and total
head number are preserved exactly. The reason is local: head motion
replaces `L H` by `H R` without changing those three affected pair
labels; other rules preserve each site's L/R/head category. A swap
only permutes bit values within a fixed orientation. Thus the added
backgrounds do not introduce finite-K leakage from the legal grammar.

Preserving the legal grammar does **not** mean preserving the clock
ground code. Backgrounds can couple that code to higher clock levels;
their dressing is part of the unproved finite-coupling matching budget.

## Independent full-Fock reduction

For n=2 the vacuum clock has three vertices, energy `-sqrt(2)`, and
orthonormal ground vector

```
v=(1/2,1/sqrt(2),1/2), alpha=1/2,
Delta=2-sqrt(2), a=Delta+sqrt(2)=2,
t0=lambda^2 alpha^4 g^2=lambda^2 g^2/16.
```

The auditor enumerates the 576 physical excited two-cell states
`(head_left,head_right,j_left,j_right,bits)` with both heads A/B,
each j=0,1,2, and all sixteen four-bit words. The matrices are built
directly from A's signed physical walks and the conversion on the bit
immediately right of the head. In particular, the calculation does
not assume Gaussianity or fit only the one-particle block.

Let A be that excited Hamiltonian minus the two-clock vacuum energy,
C its conversion with g removed, and S the literal port source with
`lambda alpha^2` removed. The physical source is -AB+BA at positions
(2,0), with **no parity inserted by hand**. Define

```
K_r = -S^dagger A^-1 (C A^-1)^r S.
```

K0 is scalar, K1=K3=0, K2 is Gaussian on the whole sixteen-dimensional
code, and K4 consists of a constant, a quadratic term, and the saved
nonzero normal-ordered quartic. The combined K2 onsite matrix cancels
between the two ends of each cell.

| Independent check | Maximum residual |
|---|---:|
| Linear-system equations | 1.12e-16 |
| Physical hopping versus exact rational scalar hopping | 6.94e-18 |
| K2 minus full-Fock quadratic reconstruction | 2.09e-17 |
| K4 minus constant/quadratic/quartic reconstruction | 1.74e-17 |
| Combined K2 onsite matrix | 1.39e-17 |
| Projected physical fields and real/imaginary swaps versus full-Fock quadratic operators | 0 |

These are floating residuals, not interval bounds. The scalar coefficient
is also independently exact: invert the rational 9 by 9 matrix
`(2I-adjacency(path_3)) tensor I + I tensor (2I-adjacency(path_3))`.
For `x=R|2,0>`, `U_i=(|i><i| tensor I)x`,
`V_j=(I tensor |j><j|)x`, obtain

```
T_ij=-2 U_i^T R V_j,
T = [ -4071/1404928,  -1367/702464
      -12343/702464, -9/1024 ].
```

The physical projection yields

```
M=mu I+eta diag(3/4,1/4)
  +(1/2)[kappa |0><1|+conj(kappa)|1><0|].
```

Each individual LL or RR swap has coefficient 1/4. Giving the literal
directed swaps coefficient `+2 i delta` therefore gives `M_01=+i delta`.
The sign has been checked by acting on physical bit words, not chosen
after the band calculation.

## Exact chiral finite certificate

Set `S_T=(T+T^T)/2`, `A_T=(T-T^T)/2`. Then

```
det S_T=-4302981/61681958912,
det T=-538213/61681958912,
a=(A_T)_01=1/128,
rho^2=3764768/4302981.
```

With c=1/5, r=2/3, `x0=(1-rho^2)c`, and
`epsilon=2 sqrt[rho^2+(1-rho^2)(r^2-rho^2 c^2)]`, define
`M0=epsilon |S_T|-2x0 S_T`. The physical controls reproduce M0 with

```
mu    =  .026706778130655348...
eta   = -.01358998038974145...
Re kappa = .02251040608231910...
```

The algebraic definitions, not these printed decimals, define the point.
Take `delta=1/10000`, `Im kappa=2 delta`, and
`M=M0+[[0,i delta],[-i delta,0]]`. Direct expansion gives

```
det[M+T exp(ik)+T^T exp(-ik)]
 = C[r^2-(cos k-c)^2]-4 a delta sin k-delta^2,
C=-4 det T>0.                                           (1)
```

The auditor independently checks (1) numerically in the physical
orthonormal code (residual below 8e-19) and then substitutes
`q=tan(k/2)` into its **rational** right-hand side. Multiplying by
`(1+q^2)^2` gives a quartic. Four disjoint rational sign-changing
intervals exhaust its degree, proving all four roots real and simple.
Their unit-circle representatives are rational functions of q.
Exact triangle bounds on all 45 differences between their ten unordered
pair products prove the minimum pair-sum chord is **greater than 1/4**.
The author's sharper bound .2648307629302608 is consistent with this
independent, slightly weaker certificate.

| k, approximate | Physical eigenvalue slope, in units t0 |
|---:|---:|
| -2.119397853253471 | +.0008575381350683 |
| -.460833318173670 | -.0012914955853053 |
| +.595948678444747 | +.0010744682141053 |
| +1.984282492982394 | -.0007561289443180 |

The slopes use normalized physical eigenvectors, never a nonunitary
congruence. The exact real-point positive trace bound continues to hold
because the chiral term does not change the trace, so the other band
stays nonzero at every root. These are two right-moving and two
left-moving branches of the leading symbol. No central charge is
measured or established from this count.

The first derivative of the formerly coincident pair-sum difference is
`8a/(Cr)=1445670912/538213`, which is nonzero. The script additionally
checks delta=1e-6, with the weaker exact pair-chord lower bound 1/500.
The selected delta=1e-4 has a numerical minimum pair chord .26483076293.
The author subsequently supplied an exact independent-control box:
each of mu, eta, Re kappa, and Im kappa can vary by 1e-6 while the
leading T remains fixed, with pair chord greater than .13471588.
The auditor checked that proof and source code: the perturbation norm
is less than 3e-6, the determinant change is at most 4.80009e-7,
the central endpoint determinant margin exceeds 6.82387e-7, and the
positive trace and separated enlarged root boxes suffice. This box
was source-audited, rather than independently reimplemented here.
It excludes finite-g, finite-port, and scalar-hopping perturbations.

## Reciprocal control: a genuine adverse interaction result

At delta=0, the only distinct-pair momentum collision is
`k0+k3=k1+k2=0`. The full physical K4 generates nonzero pair transfer.
Using the actual orthonormal eigenvectors and the antisymmetrized
two-cell wedge projection of the saved quartic yields

```
v1=.0008113063125256, v2=.0011865396579954,
G1=.0030308168665716, G2=.0074690410544733,
Gx=.0044630765220346, |J|=.0026056717801127.
```

Velocities multiply t0; quartics multiply `t0 g^2`. In the two-channel
leading weak-coupling convention used by the distinct resonant audit,

```
D=G1/(2pi v1)+G2/(2pi v2)-2Gx/[pi(v1+v2)],
Y=|J| sqrt[1/(2pi^2 v1 v2)+2/(pi^2(v1+v2)^2)],
D=.1742359787844 g^2, Y=.8378611660030 g^2,
D-Y=-.6636251872185 g^2.
```

Thus this point is outside `D>|Y|`, the irrelevant basin of
`dD/dell=-Y^2`, `dY/dell=-DY`. Since `D^2-Y^2<0`, this leading flow
eventually grows to strong coupling. It does not identify the eventual
microscopic phase or central charge. This is a result about the actual
generated interaction, not an inference from a failed pair-sum test.
At delta=1e-4, the pair-transfer momentum is separated instead; finite
dressing must still be bounded against that separation before making
an infrared conclusion.

## Sector audit and arbitrary-n limitations

The manager's [SELECTION.md](../SELECTION.md) is correct under its stated
zero-port hypotheses. The A parity gauge leaves the LL/RR swaps unchanged,
because they permute either two crossed or two uncrossed bits. Fields are
diagonal. Hence at g=0 every charged cell is the W-cell Hamiltonian plus
Delta, including backgrounds; conversion is a disjoint matching with norm
at most |g|. The uniform charged-cell gap bound is `Delta-|g|`.

Boundary intervals containing a head are exactly `L* H R*`. Headless
intervals and the uniform all-L/all-R rings obey the per-site background
norm bound, including illegal intervals. With nonnegative K,
`2 epsilon_bg<gamma`, `Delta>|g|`, and length divisible by the selected
cell size, the manager's density comparison covers all physical sectors.
This audit confirmed the decomposition and the bound. Turning on the
port remains a separate interacting defect problem; an extensive norm
estimate cannot automatically resolve a dilute defect.

The n=2 control synthesis exploits the dimension of a 2 by 2 Hermitian
matrix. In general the same literal controls produce only a diagonal
span from `I` and `diag(p_i)`, and nearest-neighbour logical hopping
profiles from the LL and RR swaps, where

```
p_i=sum_(j>i) v_j^2,
(B_L)_(i,i+1)=sum_(j>=i+2) v_j^2,
(B_R)_(i,i+1)=sum_(j<=i) v_j^2.
```

They do not supply an arbitrary Hermitian M_n. Additional boundary
diagonals can enlarge this structured span but cannot be silently
replaced by individually addressed logical fields. This is a control
limitation, not an obstruction to every structured all-n construction.
No n=3 or arbitrary-n band claim follows from this finite audit.

Other remaining requirements are uniform matching in the thermodynamic
limit, finite-coupling bounds on the generated interactions and momentum
drift, and an all-n mechanism. The small background and port/conversion
scales remain a coefficient hierarchy; seven physical states do not make
the seed a near-equal-coefficient Hamiltonian.

## Eight-state side audit

[audit_d8_local.py](audit_d8_local.py) independently reconstructs the
asymmetric one-express candidate on
`L0,L1,R0,R1,W,A,B,XA`. It retains A/XA endpoint switches, ports
`WW <-> XA B` and `WW <-> B A`, and the ordinary conversion.
All 2,944 four-site contexts of its 23 directed rules and adjoints
preserve every F_i, B_i, Q, and head number. The full generic bond has
46 off-diagonal directed matrix units. This is a local invariance result,
not an assertion that its effective bands pass.

At zero port and f=0, D>=0, the operator bound
`Delta_min-|sw|-|td|-|g|>0` is sufficient to keep every charged one-head
cell above its W counterpart. This remains valid at zero payload length,
where endpoint switch amplitudes can add. The d=8 band's onsite
cancellation and arbitrary-n mechanism require their own checks; the
auditor does not transfer the d=9 certificate.

## Reproduction

From the repository root, with numpy and scipy and one thread:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 \
  contrib/unbounded_smaller_d_20261128/independent_audit/audit_d7.py \
  --n 2 --output contrib/unbounded_smaller_d_20261128/independent_audit/audit_d7_n2.json
python3 contrib/unbounded_smaller_d_20261128/independent_audit/audit_d8_local.py
```

The recorded d7 algebra takes about .02 seconds; the largest matrix is
the 576-state sparse excited block, with sixteen right-hand sides. The
actual local interpreter was
`/private/tmp/quartet-20261125-venv/bin/python` (numpy 2.5.5,
scipy 1.18.1). No sustained many-body computation ran on the Mac.
Use IAS for any expanded n=3/full-Fock campaign. Saved outputs are
[audit_d7_n2.json](audit_d7_n2.json) and
[audit_d8_local.json](audit_d8_local.json).
